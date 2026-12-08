/*
 * prepare.c -- the PrepareGenome command of main.py.
 */
#define _GNU_SOURCE
#include "prepare.h"

#include <stdint.h>
#include <stdlib.h>
#include <string.h>

#include "cpgtable.h"
#include "gfaprep.h"
#include "pyout.h"
#include "pytext.h"
#include "sysexec.h"
#include "util.h"

/*
 * for line in pipe: line = line.decode("utf-8"); freport.write(line)
 * The lines of a pipe end with "\n" only.
 */
static void copy_lines(py_text_file *freport, const strbuf *text, const char *cmd)
{
    size_t at = 0;
    while (at < text->n) {
        const char *end = memchr(text->s + at, '\n', text->n - at);
        const size_t n = end ? (size_t)(end - (text->s + at)) + 1 : text->n - at;
        if (!utf8_valid((const unsigned char *)text->s + at, n))
            die("the output of `%s` is not UTF-8 text (Python: UnicodeDecodeError)", cmd);
        ptf_write(freport, text->s + at, n);
        at += n;
    }
}

void prepare_genome(const prepare_options *o)
{
    char *fn_report = xasprintf("%s.prepare.genome.report.txt", o->prefix);
    /*
     * The report is written by this program and, in between, by the vg commands that append to
     * it. Python keeps its own text in the buffers of the file object and writes it where its
     * file position is, which is not the end of the file: the same is done here.
     */
    py_text_file *freport = ptf_open(fn_report);
    set_exit_hook(ptf_close_all);

    strbuf vg_log = {NULL, 0, 0};
    vg_binary_check(o->vg_path, &vg_log);
    if (!utf8_valid((const unsigned char *)o->vg_path, strlen(o->vg_path))) /* freport.write(vg_log+"\n\n") fails */
        die("the path of vg is not UTF-8 text and cannot be written into %s (Python: UnicodeEncodeError)", fn_report);
    sb_adds(&vg_log, "\n\n");
    ptf_write(freport, vg_log.s, vg_log.n);
    sb_free(&vg_log);

    char *original_gfa_with_lambda = xasprintf("%s.wl.gfa", o->prefix);
    char *wl_prefix = xasprintf("%s.wl", o->prefix);
    char *gfa_c2t = xasprintf("%s.wl.C2T.gfa", o->prefix);
    char *gfa_g2a = xasprintf("%s.wl.G2A.gfa", o->prefix);
    char *graph_all_cpg_fp = xasprintf("%s.cpg.tsv", o->prefix);
    char *replacement_json = xasprintf("%s.wl.node.replacement.json", o->prefix);

    const int64_t lambda_segment_id = gfa_add_lambda(o->gfa, original_gfa_with_lambda, o->lambda);
    if (!o->lambda) ptf_puts(freport, "NO lambda phage genome provided. \nNOT able to estimate conversion rate.");
    else {
        char *line = xasprintf("Insert lambda phage genome into genome graph as segment: %lld\n",
                               (long long)lambda_segment_id);
        ptf_puts(freport, line);
        free(line);
    }

    if (!o->trim) gfa_convert(original_gfa_with_lambda, wl_prefix);

    gfa_memory *g = gfa_memory_parse(original_gfa_with_lambda);
    gfa_replacement ct, ga;
    if (o->trim) {
        gfa_memory_replacement(g, 'C', 'T', &ct);
        gfa_memory_write_converted(g, gfa_c2t, 'C', 'T', &ct);
        gfa_memory_replacement(g, 'G', 'A', &ga);
        gfa_memory_write_converted(g, gfa_g2a, 'G', 'A', &ga);
    } else {
        gfa_memory_replacement(g, 'C', 'T', &ct);
        gfa_memory_replacement(g, 'G', 'A', &ga);
    }
    gfa_replacement_json(g, replacement_json, &ct, &ga);
    gfa_replacement_free(&ct);
    gfa_replacement_free(&ga);
    gfa_memory_free(g);

    const char *const converted[2] = {gfa_c2t, gfa_g2a};
    for (int k = 0; k < 2; k++) {
        const char *gfa_file_path = converted[k];
        /* index_prefix = gfa_file_path[:-4] */
        char *index_prefix = xstrdup(gfa_file_path);
        index_prefix[strlen(index_prefix) - 4] = 0;
        char *cmd = xasprintf("%s autoindex -g %s -p %s -w giraffe -t %lld >> %s 2>&1", o->vg_path, gfa_file_path,
                              index_prefix, o->threads, fn_report);
        strbuf fout = {NULL, 0, 0}, flog = {NULL, 0, 0};
        shell_command c = command_start(cmd, NULL);
        command_collect(&c, &fout, &flog);
        copy_lines(freport, &fout, cmd);
        copy_lines(freport, &flog, cmd);
        command_wait(&c, cmd);
        sb_free(&fout);
        sb_free(&flog);
        free(cmd);
        free(index_prefix);
    }

    graph_cpg_table(o->gfa, graph_all_cpg_fp);

    ptf_close(freport);
    set_exit_hook(NULL);

    free(fn_report);
    free(original_gfa_with_lambda);
    free(wl_prefix);
    free(gfa_c2t);
    free(gfa_g2a);
    free(graph_all_cpg_fp);
    free(replacement_json);
}
