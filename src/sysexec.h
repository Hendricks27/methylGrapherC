/*
 * sysexec.h -- commands run through the shell, as utility.SystemExecute does with
 * subprocess.Popen(cmd, shell=True).
 */
#ifndef MGC_SYSEXEC_H
#define MGC_SYSEXEC_H

#include <sys/types.h>

#include "pytext.h"

typedef struct {
    pid_t pid;
    int out; /* the standard output of the command arrives here */
    int err; /* its standard error, or -1 if that goes to a file */
} shell_command;

/*
 * Starts /bin/sh -c cmd. The standard output is a pipe; the standard error is a pipe too, or is
 * appended to the file `stderr_path`. The command has the standard input of this program and
 * none of its other open files.
 */
shell_command command_start(const char *cmd, const char *stderr_path);

/* Everything the two pipes deliver until both are closed. */
void command_collect(shell_command *c, strbuf *out, strbuf *err);

/*
 * Waits for the command. The Python program does not look at how it ended, and neither does
 * this one; a command that did not end with 0 is mentioned on the standard error.
 */
void command_wait(shell_command *c, const char *cmd);

/*
 * utility.vg_binary_check(): runs "<vg_path> version"; `log` gets the text the function returns,
 * the result is whether a version was found in it.
 */
int vg_binary_check(const char *vg_path, strbuf *log);

#endif
