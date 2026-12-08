/*
 * workdir.h -- what methylGrapher's Python MethylCall reads from and leaves in the files around
 * a run, apart from the records themselves.
 */
#ifndef MGC_WORKDIR_H
#define MGC_WORKDIR_H

#include <stddef.h>

typedef struct {
    char **name;
    size_t count;
} name_list;

/*
 * Checks that only look at the files (nothing is opened or changed):
 *
 *  - inputs and existing result files must be regular files: a pipe can be read only once and
 *    cannot be written at file offsets;
 *  - temporary files that an interrupted run of the Python program left in the work directory
 *    (mcall.<worker>.<split>.tmp, gcall.<worker>.<split>.tmp) must be something a new run of it
 *    would simply overwrite and delete. With genotyping off it would read left-over gcall files
 *    into its result; that is not reproduced.
 *
 * Ends the program (unsupported) otherwise. Returns the left-over files to delete.
 * `inputs` and `outputs` end with a NULL entry.
 */
name_list workdir_check(const char *const *inputs, const char *const *outputs, const char *work_dir,
                        int genotyping, long long threads);

/*
 * Make sure files can be created and deleted in the work directory: the Python program keeps its
 * temporary files there and does not get through without. Ends the program (unsupported) otherwise.
 */
void workdir_probe(const char *work_dir);

/*
 * Delete the left-overs found by workdir_check(). The Python program overwrites them when it
 * starts and deletes them in its last step, so after a run they are gone. To be called once the
 * input can no longer be declined and before the first result file is opened: a run that is
 * declined leaves everything as it was, and one that cannot delete them ends (as an error)
 * without having written a result.
 */
void workdir_remove_leftovers(const char *work_dir, name_list *leftovers);

#endif
