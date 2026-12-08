/*
 * sysexec.c -- commands run through the shell, as utility.SystemExecute does.
 */
#define _GNU_SOURCE
#include "sysexec.h"

#include <errno.h>
#include <fcntl.h>
#include <poll.h>
#include <signal.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <sys/wait.h>
#include <unistd.h>

#include "util.h"

shell_command command_start(const char *cmd, const char *stderr_path)
{
    shell_command c = {-1, -1, -1};
    int out_pipe[2], err_pipe[2] = {-1, -1};
    int err_file = -1;
    if (pipe2(out_pipe, O_CLOEXEC) != 0) die("cannot create a pipe: %s", strerror(errno));
    if (stderr_path) {
        /* open(stderr, "a") */
        err_file = open(stderr_path, O_WRONLY | O_CREAT | O_APPEND | O_CLOEXEC, 0666);
        if (err_file < 0) die("cannot open %s: %s", stderr_path, strerror(errno));
    } else if (pipe2(err_pipe, O_CLOEXEC) != 0) die("cannot create a pipe: %s", strerror(errno));

    fflush(stdout);
    fflush(stderr);
    const long max_fd = sysconf(_SC_OPEN_MAX);
    const pid_t pid = fork();
    if (pid < 0) die("cannot start a process: %s", strerror(errno));
    if (pid == 0) {
        /* dup2 clears the close-on-exec flag of the copy */
        if (dup2(out_pipe[1], 1) < 0 || dup2(stderr_path ? err_file : err_pipe[1], 2) < 0) _exit(127);
        for (int fd = 3; fd < (max_fd > 0 ? max_fd : 65536); fd++) close(fd);
        /* subprocess.Popen(restore_signals=True): the signals that Python ignores are back for the command */
        signal(SIGPIPE, SIG_DFL);
        signal(SIGXFSZ, SIG_DFL);
        execl("/bin/sh", "/bin/sh", "-c", cmd, (char *)NULL);
        _exit(127);
    }
    close(out_pipe[1]);
    if (stderr_path) close(err_file);
    else close(err_pipe[1]);
    c.pid = pid;
    c.out = out_pipe[0];
    c.err = err_pipe[0];
    return c;
}

void command_collect(shell_command *c, strbuf *out, strbuf *err)
{
    struct pollfd fds[2] = {{c->out, POLLIN, 0}, {c->err, POLLIN, 0}};
    strbuf *const to[2] = {out, err};
    int open_count = (c->out >= 0) + (c->err >= 0);
    while (open_count) {
        if (poll(fds, 2, -1) < 0) {
            if (errno == EINTR) continue;
            die("cannot wait for the output of a command: %s", strerror(errno));
        }
        for (int i = 0; i < 2; i++) {
            if (fds[i].fd < 0 || !(fds[i].revents & (POLLIN | POLLHUP | POLLERR))) continue;
            sb_reserve(to[i], 65536);
            const ssize_t got = read(fds[i].fd, to[i]->s + to[i]->n, 65536);
            if (got < 0) {
                if (errno == EINTR) continue;
                die("cannot read the output of a command: %s", strerror(errno));
            }
            if (got == 0) {
                close(fds[i].fd);
                fds[i].fd = -1; /* poll() skips it from now on */
                open_count--;
            } else to[i]->n += (size_t)got;
        }
    }
    c->out = c->err = -1;
}

void command_wait(shell_command *c, const char *cmd)
{
    if (c->out >= 0) close(c->out);
    if (c->err >= 0) close(c->err);
    c->out = c->err = -1;
    int status = 0;
    pid_t got;
    do got = waitpid(c->pid, &status, 0);
    while (got < 0 && errno == EINTR);
    if (got < 0) die("cannot wait for a command: %s", strerror(errno));
    if (WIFEXITED(status) && WEXITSTATUS(status) != 0)
        logmsg("warning: this command ended with exit status %d (as in the Python program, the run goes on): %s",
               WEXITSTATUS(status), cmd);
    else if (WIFSIGNALED(status))
        logmsg("warning: this command was ended by signal %d (as in the Python program, the run goes on): %s",
               WTERMSIG(status), cmd);
}

int vg_binary_check(const char *vg_path, strbuf *log)
{
    char *cmd = xasprintf("%s version", vg_path);
    strbuf out = {NULL, 0, 0}, err = {NULL, 0, 0};
    shell_command c = command_start(cmd, NULL);
    /* The Python program waits for the command first and reads then: it never returns if the
       command writes more than a pipe holds. Reading first gives the same text without that. */
    command_collect(&c, &out, &err);
    command_wait(&c, cmd);

    /* each line goes through .decode('utf-8') */
    if (!utf8_valid((const unsigned char *)out.s, out.n) || !utf8_valid((const unsigned char *)err.s, err.n))
        die("the output of `%s` is not UTF-8 text (Python: UnicodeDecodeError)", cmd);

    const size_t from = log->n;
    sb_printf(log, "Checking vg binary @ %s\n", vg_path);
    sb_add(log, out.s, out.n);
    sb_add(log, err.s, err.n);

    /* re.compile(r"vg version v\d*.\d*.\d*").findall(res): the words, then two characters on the same line */
    static const char words[] = "vg version v";
    const size_t nwords = sizeof words - 1;
    int found = 0;
    const unsigned char *text = (const unsigned char *)log->s + from;
    const size_t n = log->n - from;
    for (size_t i = 0; !found && i + nwords <= n; i++) {
        const unsigned char *hit = memmem(text + i, n - i, words, nwords);
        if (!hit) break;
        i = (size_t)(hit - text);
        size_t at = i + nwords;
        int chars = 0;
        while (chars < 2 && at < n && text[at] != '\n') {
            at += utf8_first(text + at, n - at);
            chars++;
        }
        found = chars == 2;
    }
    sb_adds(log, found ? "Success: vg binary seems to be fine\n" : "Error: Cannot find vg version\n");
    sb_free(&out);
    sb_free(&err);
    free(cmd);
    return found;
}
