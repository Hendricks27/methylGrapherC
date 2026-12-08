/*
 * config.h -- config.ini as main.py reads it.
 */
#ifndef MGC_CONFIG_H
#define MGC_CONFIG_H

#include <stddef.h>

typedef struct {
    /*
     * The vg executable: "vg" without a config file (or with one the Python code trips over),
     * otherwise the vg_path entry of [default]. NULL where the Python program has None (a config
     * file without that entry); in a command line None is then written as the word "None".
     */
    char *vg_path;
    /* The entry has a NUL character (the text above ends there): Python cannot start a command with it. */
    int vg_path_has_nul;
    /* The thread entry of [default] as it is written; NULL where there is none (or None). */
    char *thread_text;
    size_t thread_len;
    /* Set by config_threads(). The default number of threads: int() of the entry, 1 where that fails. */
    long long threads;
    /*
     * Set by config_threads(). Not NULL: the thread entry is a number that Python reads and this
     * program does not (digits outside ASCII, more than 18 digits). It matters only if no -t or
     * -thread replaces it; the text says what is wrong.
     */
    const char *threads_problem;
} config_values;

/*
 * utility.ConfigParser("config.ini") and the two get() calls of main.py. Like the Python class
 * it looks at ./config.ini, then "~/config.ini" (taken literally), then the directory of the
 * program; the last one that exists is used.
 */
config_values config_read(void);

/*
 * "thread = int(thread)" of main.py: fills in threads and threads_problem. It is apart from the
 * reading because int() is not the same in every Python (pynum.h), and the command line, which
 * may say which Python is followed, is looked at after config.ini.
 */
void config_threads(config_values *c);

#endif
