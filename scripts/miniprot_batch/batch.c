// TipSeek batch driver for miniprot 0.18. Each target has its own block
// coordinates, score thresholds, secondary ranking and GFF numbering.
#include <stdlib.h>
#include <string.h>
#include <limits.h>
#include "mppriv.h"

extern uint32_t *mp_idx_boff(const mp_ntdb_t *, int32_t, uint32_t *);

// The patched mapper calls this in place of reading the dense prefix array.
// Lower bound gives exactly the number of block pairs with a smaller key.
int64_t ts_rank(const mp_idx_t *idx, uint32_t key)
{
    int64_t lo = 0, hi = idx->n_kb;
    while (lo < hi) {
        int64_t mid = lo + (hi - lo) / 2;
        if (idx->ki[mid] < key) lo = mid + 1;
        else hi = mid;
    }
    return lo;
}

// Defined in the pinned mapper by build.py.
extern mp_reg1_t *ts_map(const mp_idx_t *, int, const char *, int *, mp_tbuf_t *,
                         const mp_mapopt_t *, const char *, const mp64_v *);
extern void ts_emit(const mp_idx_t *, const mp_mapopt_t *, mp_bseq1_t *,
                    mp_reg1_t *, int32_t, kstring_t *, int64_t *);

typedef struct {
    int n;
    mp_bseq1_t *queries;
    mp64_v *sketches;
    mp_tbuf_t *buf;
    kstring_t str;
} panel_t;

static void release_panel(panel_t *p)
{
    for (int i = 0; i < p->n; ++i) {
        free(p->queries[i].name);
        free(p->queries[i].seq);
        free(p->queries[i].comment);
        if (p->sketches) free(p->sketches[i].a);
    }
    free(p->queries);
    free(p->sketches);
    free(p->str.s);
    mp_tbuf_destroy(p->buf);
}

static int prepare_panel(panel_t *p, const char *file)
{
    mp_bseq_file_t *fp = mp_bseq_open(file);
    if (!fp) return 1;
    p->queries = mp_bseq_read(fp, INT64_MAX, 0, &p->n);
    mp_bseq_close(fp);
    if (!p->n) return 1;
    p->buf = mp_tbuf_init();
    p->sketches = calloc(p->n, sizeof(*p->sketches));
    if (!p->sketches || !p->buf) return 1;
    mp_idxopt_t io;
    mp_idxopt_init(&io);
    for (int i = 0; i < p->n; ++i) {
        mp_bseq1_t *q = &p->queries[i];
        mp64_v *sketch = &p->sketches[i];
        mp_sketch_prot(NULL, q->seq, q->l_seq, io.kmer, io.mod_bit, sketch);
        if (sketch->n > 1) radix_sort_mp64(sketch->a, sketch->a + sketch->n);
    }
    return 0;
}

static int align_one(mp_ntdb_t *target, panel_t *panel, const mp_mapopt_t *opt)
{
    mp_idx_t idx = {0};
    mp64_v pairs[2] = {{0}};
    mp_idxopt_init(&idx.opt);
    idx.opt.min_aa_len = 10;
    idx.nt = target;
    idx.bo = mp_idx_boff(target, idx.opt.bbit, &idx.n_block);
    uint8_t *seq = malloc(target->l_seq);
    if (!seq || !idx.bo) return 1;
    // mp_sketch_nt4 sorts and deduplicates. Block numbers on the two
    // strands are disjoint, with forward blocks ordered before reverse.
    for (int rev = 0; rev < 2; ++rev) {
        int64_t len = mp_ntseq_get(target, 0, 0, -1, rev, seq);
        if (len != target->l_seq) return 1;
        mp_sketch_nt4(NULL, seq, len, idx.opt.min_aa_len, idx.opt.kmer,
                      idx.opt.mod_bit, idx.opt.bbit, idx.bo[rev], &pairs[rev]);
    }
    free(seq);
    size_t n = pairs[0].n + pairs[1].n;
    idx.n_kb = n;
    idx.ki = calloc(n, sizeof(*idx.ki));
    idx.kb = calloc(n, sizeof(*idx.kb));
    if (n && (!idx.ki || !idx.kb)) return 1;
    size_t cursor[2] = {0};
    for (size_t j = 0; j < n; ++j) {
        int rev = cursor[0] == pairs[0].n ||
            (cursor[1] < pairs[1].n &&
             pairs[1].a[cursor[1]] < pairs[0].a[cursor[0]]);
        uint64_t pair = pairs[rev].a[cursor[rev]++];
        idx.ki[j] = pair >> 32;
        idx.kb[j] = (uint32_t)pair;
    }
    free(pairs[0].a);
    free(pairs[1].a);
    printf("##tipseek-target %s\n", target->ctg[0].name);
    puts("##gff-version 3");
    int64_t id = 0;
    for (int i = 0; i < panel->n; ++i) {
        mp_bseq1_t *q = &panel->queries[i];
        int n_reg = 0;
        mp_reg1_t *reg = ts_map(&idx, q->l_seq, q->seq, &n_reg, panel->buf,
                                opt, q->name, &panel->sketches[i]);
        ts_emit(&idx, opt, q, reg, n_reg, &panel->str, &id);
    }
    free(idx.ki);
    free(idx.kb);
    free(idx.bo);
    return ferror(stdout);
}

int main(int argc, char **argv)
{
    if (argc == 2 && !strcmp(argv[1], "--version")) {
        puts("tipseek-batch-v2 " MP_VERSION);
        return 0;
    }
    if (argc != 4) return 2;
    char *end;
    long intron = strtol(argv[1], &end, 10);
    if (!argv[1][0] || *end || intron < 0 || intron > INT_MAX) return 2;
    mp_start();
    mp_verbose = 1;
    mp_mapopt_t opt;
    mp_mapopt_init(&opt);
    opt.flag |= MP_F_GFF;
    opt.sp_model = 1;
    opt.bw = opt.max_intron = intron;
    opt.min_chn_cnt = 2;
    opt.out_cov = 0;
    opt.out_sim = 0.20;
    opt.best_n = opt.out_n = 32;
    if (mp_mapopt_check(&opt) < 0 || ns_make_tables(MP_CODON_STD) < 0) return 2;
    mp_ntdb_t *all = mp_ntseq_read(argv[2]);
    if (!all) return 2;
    panel_t panel = {0};
    int failed = !all->n_ctg || prepare_panel(&panel, argv[3]);
    for (int i = 0; !failed && i < all->n_ctg; ++i) {
        // Views keep the absolute packed-sequence offset but expose only
        // contig 0 to miniprot, including for odd base offsets.
        mp_ntdb_t view = *all;
        view.n_ctg = 1;
        view.ctg = all->ctg + i;
        view.l_seq = view.ctg->len;
        failed = !view.l_seq || align_one(&view, &panel, &opt);
    }
    release_panel(&panel);
    mp_ntseq_destroy(all);
    if (failed) return 1;
    if (!strcmp(argv[2], "-")) puts("##tipseek-batch-end");
    return fflush(stdout) || ferror(stdout);
}
