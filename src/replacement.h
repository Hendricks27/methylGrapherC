/*
 * replacement.h -- the node replacement table through a complete JSON reader.
 */
#ifndef MGCALL_REPLACEMENT_H
#define MGCALL_REPLACEMENT_H

#include "kernel.h"

/*
 * Read the table at `path` as Python's json module would and apply it to the graph in `ctx`.
 * Used when the kernel's own reader (mg_load_replacements) does not recognise the layout.
 * Ends the program if the file cannot be read or is not such a table.
 */
void replacements_load_general(mg_ctx *ctx, const char *path);

/*
 * The reading half of it: the entries of the table whose name is a plain segment id, in the
 * order in which they take effect (a later entry for a name replaces an earlier one). A target
 * that is not a plain segment id is 0xFFFFFFFF. The two arrays are the caller's to free.
 */
void replacements_parse(const char *path, uint32_t **from, uint32_t **to, uint64_t *count);

#endif
