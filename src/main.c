/*
 * main.c -- methylGrapherC: methylGrapher (short reads, WGBS) as one compiled program.
 *
 *     methylGrapherC <command> <arguments>
 *
 * This file is main.py: config.ini, the command line, and the commands, which have the names
 * and the arguments of "methylGrapher <command>". What the commands do is in the other sources:
 *
 *     PrepareGenome   prepare.c (gfaprep.c, cpgtable.c, sysexec.c, pyout.c)
 *     Align, mergegaf align.c (fastq.c)
 *     MethylCall      methylcall.c (kernel.c, genotype.c, cgval.c, replacement.c, workdir.c)
 *     ConversionRate  convrate.c
 *     MergeCpG        mergecpg.c
 *     Main            Align, then MethylCall
 */
#define _GNU_SOURCE
#include <ctype.h>
#include <errno.h>
#include <fcntl.h>
#include <limits.h>
#include <signal.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <sys/resource.h>
#include <unistd.h>

#include "commands.h"
#include "config.h"
#include "pynum.h"
#include "pyout.h"
#include "pytext.h"
#include "sysexec.h"
#include "util.h"

#include "help_text.inc"

/* The kernel compares 64-bit integers; no value it reads has more than 18 digits. */
#define THRESHOLD_LIMIT 1000000000000000000ll

/* print(help.help_text()) */
static void print_help(void)
{
    out_write(HELP_TEXT, sizeof HELP_TEXT - 1);
    out_write("\n", 1);
}

/* ------------------------------------------------------------------------- */
/* the command line, as main.py reads it                                      */
/* ------------------------------------------------------------------------- */

typedef struct {
    const char *key, *value;
} option;

static option *g_options;
static size_t g_noptions;

/* kvargs.get(key): the last value given for it, or NULL */
static const char *given(const char *key)
{
    const char *value = NULL;
    for (size_t i = 0; i < g_noptions; i++)
        if (strcmp(g_options[i].key, key) == 0) value = g_options[i].value;
    return value;
}

/*
 * Arguments that are not UTF-8 text. Python has them as text all the same: every byte that is no
 * text is a character of its own (a lone surrogate), which is no blank, no digit and no letter.
 * As a file name such an argument works, and it is used here as it is. Python fails only where it
 * has to write such a character as text: on the standard output (an unknown command, a stray
 * argument, the vg_path that vg_check prints), into the report of PrepareGenome (the vg_path) or
 * into the log of an alignment (the command with its file names). The run ends there with exit
 * status 1, and so does this program, at the same place.
 */
static int is_text(const char *s)
{
    return utf8_valid((const unsigned char *)s, strlen(s));
}

/* utility.parse_bool, and what main.py does with its ValueError */
static int parse_bool(const char *option_name, const char *value, int fallback)
{
    if (!value) return fallback;
    /* value.strip().lower(): no text outside ASCII becomes one of the ten words by that */
    const unsigned char *s = (const unsigned char *)value;
    size_t n = strlen(value);
    py_strip(&s, &n);
    char word[8];
    if (n < sizeof word) {
        for (size_t i = 0; i < n; i++) word[i] = (char)((s[i] >= 'A' && s[i] <= 'Z') ? s[i] - 'A' + 'a' : s[i]);
        word[n] = 0;
        static const char *const yes[] = {"true", "t", "yes", "y", "1"}, *const no[] = {"false", "f", "no", "n", "0"};
        for (int i = 0; i < 5; i++) {
            if (strcmp(word, yes[i]) == 0) return 1;
            if (strcmp(word, no[i]) == 0) return 0;
        }
    }
    /* sys.exit(f"-{option}: {error}") with f"Expected Y/N, yes/no, true/false, or 1/0, got {value!r}" */
    strbuf repr = {NULL, 0, 0};
    py_repr_add(&repr, (const unsigned char *)value, strlen(value));
    fflush(stdout);
    fprintf(stderr, "-%s: Expected Y/N, yes/no, true/false, or 1/0, got %s\n", option_name, sb_cstr(&repr));
    exit(EXIT_ERROR);
}

/* int(kvargs[key]); a number beyond 18 digits comes back as LLONG_MAX or LLONG_MIN */
static long long parse_int_option(const char *key, const char *value)
{
    /* int() also takes digits and blanks of other scripts, which are not followed here */
    if (is_text(value))
        for (const char *p = value; *p; p++)
            if ((unsigned char)*p >= 0x80) unsupported("-%s: a number written with characters outside ASCII", key);
    int64_t v;
    const int rc = is_text(value) ? py_parse_int(value, strlen(value), &v) : PY_INT_INVALID; /* a byte that is no text is no digit */
    if (rc == PY_INT_INVALID) {
        strbuf repr = {NULL, 0, 0};
        py_repr_add(&repr, (const unsigned char *)value, strlen(value));
        die("-%s: invalid literal for int() with base 10: %s (Python: ValueError)", key, sb_cstr(&repr));
    }
    if (rc == PY_INT_HUGE) return v > 0 ? LLONG_MAX : LLONG_MIN;
    return v;
}

static int known_command(const char *command)
{
    static const char *const commands[] = {"preparegenome", "align", "methylcall", "conversionrate", "mergecpg", "help",
                                           "-h", "--help", "main", "mergegaf", "vg_check"};
    for (size_t i = 0; i < sizeof commands / sizeof *commands; i++)
        if (strcmp(command, commands[i]) == 0) return 1;
    return 0;
}

/*
 * Descriptors 0, 1 and 2 have to exist. If the program is started with one of them closed, the
 * next file it opens gets that number, and a result file that happens to be "standard error"
 * would take the messages into the middle of its data.
 */
static void keep_standard_descriptors(void)
{
    for (;;) {
        const int fd = open("/dev/null", O_RDWR);
        if (fd < 0) break;
        if (fd > 2) { close(fd); break; }
    }
    for (int fd = 0; fd <= 2; fd++)
        if (fcntl(fd, F_GETFD) < 0) _exit(EXIT_ERROR); /* and nowhere to say so */
}

/*
 * What alignments.py does when it is imported, which is at the start of every run:
 *
 *     soft_limit, hard_limit = resource.getrlimit(resource.RLIMIT_NOFILE)
 *     assert tmp_alignment_file_count+500 < hard_limit
 *     resource.setrlimit(resource.RLIMIT_NOFILE, (tmp_alignment_file_count+500, hard_limit))
 *
 * The limit of 1500 open files is also the one vg starts with, and the one MethylCall runs with.
 */
static void limit_open_files(void)
{
    struct rlimit rl;
    if (getrlimit(RLIMIT_NOFILE, &rl) != 0) die("cannot read the limit of open files: %s", strerror(errno));
    /* Python has the limit as a signed number: "unlimited" is -1 there, and the assertion fails */
    if (!(1500 < (long long)rl.rlim_max))
        die("the hard limit of open files (ulimit -Hn) has to be a number above 1500 (Python: AssertionError)");
    rl.rlim_cur = 1500;
    if (setrlimit(RLIMIT_NOFILE, &rl) != 0) die("cannot set the limit of open files to 1500: %s", strerror(errno));
}

/*
 * Python runs with SIGPIPE and SIGXFSZ ignored: a write that these signals would answer fails
 * instead (BrokenPipeError, "File too large"), and the program ends as it does after any other
 * failed write. The commands it starts get the two signals back (sysexec.c), as with
 * subprocess.Popen.
 */
static void ignore_signals_as_python(void)
{
    signal(SIGPIPE, SIG_IGN);
    signal(SIGXFSZ, SIG_IGN);
}

/*
 * A standard output that cannot be written (a pipe nobody reads, a full disk). Python hands the
 * text printed last to the buffer of sys.stdout when the script ends, and ignores an error at
 * that point. Text that fits into the buffer stays there, the interpreter cannot write it when
 * it ends either, and that makes the status 120 whatever it was to be. Text larger than the
 * buffer is tried once and then lost without a word; the help text is such a text where the
 * buffer has 4096 bytes (pipes, devices, many file systems). The same is done here for all that
 * the program prints in one run as long as that is less than 8192 bytes (more is written earlier
 * by Python, and is not followed in detail).
 */
static void finish_standard_output(void)
{
    if (fflush(stdout) == 0 && !ferror(stdout)) return;
    if (out_pending() == 0 || !ptf_text_is_kept(STDOUT_FILENO, out_pending())) return;
    fputs(PROGRAM_NAME ": error: cannot write to the standard output\n", stderr);
    _exit(120);
}

/* "3.12" or "3.12.4": the numbers of a Python version (micro is -1 if there is none); 0 if the text is something else */
static int parse_python_version(const char *text, int *major, int *minor, int *micro)
{
    int *const part[3] = {major, minor, micro};
    int n = 0;
    const char *p = text;
    for (;;) {
        if (n == 3 || *p < '0' || *p > '9') return 0;
        int value = 0, digits = 0;
        for (; *p >= '0' && *p <= '9'; p++, digits++) {
            if (digits == 4) return 0;
            value = value * 10 + (*p - '0');
        }
        *part[n++] = value;
        if (*p == '\0') break;
        if (*p++ != '.') return 0;
    }
    return n >= 2 && *major >= 3;
}

static int g_compensated_sum = 1; /* sum() of floats as from Python 3.12 on */

/*
 * -python_version, one of the two options that methylGrapher does not have: the release of
 * CPython whose behaviour is followed where the releases differ. 0 if the option is there with
 * something that is not a version.
 */
static int use_python_version(void)
{
    const char *text = given("python_version");
    int major = 0, minor = 0, micro = -1;
    if (!text) return 1;
    if (!parse_python_version(text, &major, &minor, &micro)) return 0;
    g_compensated_sum = major > 3 || minor >= 12;
    ptf_set_python(major, minor, micro);
    py_int_set_python(major, minor, micro);
    return 1;
}

int main(int argc, char **argv)
{
    keep_standard_descriptors();
    ignore_signals_as_python();
    atexit(finish_standard_output);
    set_unsupported_note("nothing was written");
    limit_open_files();

    /* main.py looks for config.ini before it looks at its arguments */
    config_values config = config_read();
    const char *vg_path = config.vg_path ? config.vg_path : "None"; /* f"{vg_path}" of None */
    int vg_path_has_nul = config.vg_path_has_nul;

    if (argc < 2) {
        out_printf("No command specified. Use 'help' for more information.\n");
        print_help();
        return 0;
    }

    /* command = args.pop(0).lower() */
    if (!is_text(argv[1])) /* no command is written like that, and print(f"Unknown command: {command}") fails */
        die("unknown command; it is not UTF-8 text and cannot be printed (Python: UnicodeEncodeError)");
    if (!all_ascii((const unsigned char *)argv[1], strlen(argv[1])))
        unsupported("a command written with characters outside ASCII");
    char *command = xstrdup(argv[1]);
    for (char *p = command; *p; p++)
        if (*p >= 'A' && *p <= 'Z') *p = (char)(*p - 'A' + 'a');
    if (!known_command(command)) {
        out_printf("Unknown command: %s\n", command);
        return EXIT_ERROR;
    }

    g_options = xmalloc(sizeof(option) * (size_t)argc); /* kept until the program ends */
    for (int i = 2; i < argc;) {
        const char *arg = argv[i++];
        if (arg[0] != '-') {
            if (!is_text(arg)) /* print(f"Unknown argument: {arg}\n\n") fails, with nothing printed */
                die("unknown argument; it is not UTF-8 text and cannot be printed (Python: UnicodeEncodeError)");
            out_printf("Unknown argument: %s\n\n\n", arg);
            print_help();
            use_python_version(); /* if it came before this argument: for finish_standard_output() */
            return EXIT_ERROR;
        }
        if (i == argc) {
            /* sys.exit(f"{arg} requires a value") */
            strbuf text = {NULL, 0, 0};
            py_stderr_add(&text, (const unsigned char *)arg, strlen(arg));
            fflush(stdout);
            fprintf(stderr, "%s requires a value\n", sb_cstr(&text));
            return EXIT_ERROR;
        }
        g_options[g_noptions].key = arg + 1;
        g_options[g_noptions].value = argv[i++];
        g_noptions++;
    }

    /*
     * Which Python is followed decides what int() takes, so it is looked at before the numbers
     * (a value that is no version is reported further down, and is not used).
     */
    use_python_version();
    config_threads(&config); /* thread = int(thread) of the entry of config.ini */
    long long thread = config.threads;
    const char *thread_problem = config.threads_problem;

    /* in the order main.py goes through them, so that the same mistake is reported first */
    const int discard_multimapped = parse_bool("discard_multimapped", given("discard_multimapped"), 1);
    const int cg_only = parse_bool("cg_only", given("cg_only"), 1);
    const int genotyping_cytosine = parse_bool("genotyping_cytosine", given("genotyping_cytosine"), 0);
    const int compress = parse_bool("compress", given("compress"), 0);
    const int directional = parse_bool("directional", given("directional"), 1);
    const int trim = parse_bool("trim", given("trim"), 0);
    if (given("thread")) {
        thread = parse_int_option("thread", given("thread"));
        thread_problem = NULL;
    }
    if (given("t")) {
        thread = parse_int_option("t", given("t"));
        thread_problem = NULL;
    }
    if (!thread_problem && (thread == LLONG_MAX || thread == LLONG_MIN))
        thread_problem = "the number of threads is a number of more than 18 digits";
    if (given("vg_path")) {
        vg_path = given("vg_path");
        vg_path_has_nul = 0;
    }
    const char *work_dir = given("work_dir") ? given("work_dir") : "./";
    long long minimum_identity = given("minimum_identity") ? parse_int_option("minimum_identity", given("minimum_identity")) : 20;
    long long minimum_mapq = given("minimum_mapq") ? parse_int_option("minimum_mapq", given("minimum_mapq")) : 0;
    if (given("batch_size")) parse_int_option("batch_size", given("batch_size")); /* read, and not used by this program */
    const char *index_prefix = given("index_prefix");
    const char *fq1 = given("fq1");
    const char *fq2 = given("fq2");

    /* two options that methylGrapher does not have: see methylcall.h */
    const char *tmp_dir = given("tmp_dir");
    if (!use_python_version())
        die("-python_version: expected a version such as 3.12, 3.10 or 3.12.4, got '%s'", given("python_version"));
    const int compensated_sum = g_compensated_sum;

    if (minimum_identity < 0) die("minimum_identity must not be negative (Python: AssertionError)");
    if (minimum_mapq < 0) die("minimum_mapq must not be negative (Python: AssertionError)");
    /* Thresholds are compared with numbers of at most 18 digits, so anything from 10^18 on acts the same. */
    if (minimum_identity > THRESHOLD_LIMIT) minimum_identity = THRESHOLD_LIMIT;
    if (minimum_mapq > THRESHOLD_LIMIT) minimum_mapq = THRESHOLD_LIMIT;

    if (strcmp(command, "help") == 0 || strcmp(command, "-h") == 0 || strcmp(command, "--help") == 0) {
        print_help();
        return 0;
    }

    const int uses_configured_vg = strcmp(command, "preparegenome") == 0 || strcmp(command, "align") == 0 ||
                                   strcmp(command, "vg_check") == 0;
    if (uses_configured_vg && vg_path_has_nul)
        unsupported("the vg_path entry of config.ini has a NUL character, which Python cannot start a command with");
    const int uses_thread = strcmp(command, "preparegenome") == 0 || strcmp(command, "align") == 0 ||
                            strcmp(command, "methylcall") == 0 || strcmp(command, "main") == 0 ||
                            strcmp(command, "mergegaf") == 0;
    if (uses_thread && thread_problem) unsupported("%s", thread_problem);

    /* Convert genome graph (in gfa format) to full C->T and G->A converted gfa file. */
    if (strcmp(command, "preparegenome") == 0) {
        prepare_options o;
        o.gfa = given("gfa");
        o.prefix = given("prefix");
        if (!o.gfa) die("-gfa is required (Python: KeyError)");
        if (!o.prefix) die("-prefix is required (Python: KeyError)");
        o.lambda = given("lp");
        o.trim = trim;
        o.vg_path = vg_path;
        o.threads = thread;
        set_unsupported_note("the output of this step is incomplete");
        prepare_genome(&o);
        return 0;
    }

    /* Alignment and related stuff... */
    if (strcmp(command, "align") == 0) {
        if (!fq1) die("-fq1 is required (Python: AssertionError)");
        if (!index_prefix) die("-index_prefix is required (Python: AssertionError)");
        set_unsupported_note("the output of this step is incomplete");
        alignment_main(fq1, fq2, work_dir, index_prefix, compress, thread, directional, vg_path);
        return 0;
    }

    methylcall_options call;
    call.index_prefix = index_prefix;
    call.work_dir = work_dir;
    call.tmp_dir = tmp_dir;
    call.discard_multimapped = discard_multimapped;
    call.cg_only = cg_only;
    call.genotyping = genotyping_cytosine;
    call.minimum_identity = minimum_identity;
    call.minimum_mapq = minimum_mapq;
    call.threads = thread;
    call.compensated_sum = compensated_sum;

    /* Call methylation */
    if (strcmp(command, "methylcall") == 0) {
        if (!index_prefix) die("-index_prefix is required (Python: AssertionError)");
        methylcall_main(&call);
        return 0;
    }

    /* Conversion rate estimation */
    if (strcmp(command, "conversionrate") == 0) {
        if (!index_prefix) die("-index_prefix is required (Python: AssertionError)");
        conversion_rate_print(index_prefix, work_dir);
        return 0;
    }

    /* merge CpG */
    if (strcmp(command, "mergecpg") == 0) {
        if (!index_prefix) die("-index_prefix is required (Python: AssertionError)");
        set_unsupported_note("the output of this step is incomplete");
        merge_cpg(index_prefix, work_dir);
        return 0;
    }

    /* One command to run all */
    if (strcmp(command, "main") == 0) {
        if (!fq1) die("-fq1 is required (Python: AssertionError)");
        if (!index_prefix) die("-index_prefix is required (Python: AssertionError)");
        set_unsupported_note("the output of this step is incomplete");
        alignment_main(fq1, fq2, work_dir, index_prefix, compress, thread, directional, "vg"); /* main.py passes no vg_path here */
        methylcall_main(&call);
        return 0;
    }

    /* Check if vg is installed and in the path */
    if (strcmp(command, "vg_check") == 0) {
        strbuf log = {NULL, 0, 0};
        const int found_vg_binary = vg_binary_check(vg_path, &log);
        if (!is_text(vg_path)) /* print(log) fails, with nothing printed: the first line of the log has the path */
            die("the path of vg is not UTF-8 text and cannot be printed (Python: UnicodeEncodeError)");
        sb_addc(&log, '\n'); /* print(log) */
        out_write(log.s, log.n);
        return found_vg_binary ? 0 : EXIT_ERROR;
    }

    /* TMP fix if memory usage is too high */
    if (strcmp(command, "mergegaf") == 0) {
        set_unsupported_note("the output of this step is incomplete");
        alignment_merge_command(work_dir, thread);
        return 0;
    }
    return 0;
}
