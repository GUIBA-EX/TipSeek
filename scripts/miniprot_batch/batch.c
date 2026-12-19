// TipSeek batch driver for miniprot 0.18. Each target has its own block
// coordinates, score thresholds, secondary ranking and GFF numbering.
#include <stdlib.h>
#include <string.h>
#include <limits.h>
#include "mppriv.h"

extern uint32_t *mp_idx_boff(const mp_ntdb_t *, int32_t, uint32_t *);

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
    uint64_t *keys;
    size_t n_keys;
    int64_t *prefix;
    uint8_t *seq;
    uint32_t *blocks;
    size_t seq_cap, block_cap;
    mp64_v pairs[2];
} panel_t;

static void release_panel(panel_t *p)
{
    for (int i = 0; i < p->n; ++i) {
        free(p->queries[i].name);
        free(p->queries[i].seq);
        free(p->queries[i].comment);
        if (p->sketches) free(p->sketches[i].a);
    }
    free(p->keys);
    free(p->prefix);
    free(p->seq);
    free(p->blocks);
    free(p->pairs[0].a);
    free(p->pairs[1].a);
    free(p->queries);
    free(p->sketches);
    free(p->str.s);
    mp_tbuf_destroy(p->buf);
}

// Only query keys are ever probed by the initial mapper. Give them dense,
// order-preserving IDs. Keep every query occurrence and its original offset.
// Refinement uses fresh upstream sketches, never these compact IDs.
static int compact_keys(panel_t *p)
{
    size_t total = 0;
    for (int i = 0; i < p->n; ++i) {
        if (p->sketches[i].n > SIZE_MAX / sizeof(uint64_t) - total) return 1;
        total += p->sketches[i].n;
    }
    if (total && !(p->keys = malloc(total * sizeof(*p->keys)))) return 1;
    size_t k = 0;
    for (int i = 0; i < p->n; ++i)
        for (size_t j = 0; j < p->sketches[i].n; ++j)
            p->keys[k++] = p->sketches[i].a[j] >> 32;
    if (total > 1) radix_sort_mp64(p->keys, p->keys + total);
    for (size_t j = 0; j < total; ++j)
        if (!j || p->keys[j] != p->keys[j - 1])
            p->keys[p->n_keys++] = p->keys[j];
    p->prefix = calloc(p->n_keys + 1, sizeof(*p->prefix));
    if (!p->prefix) return 1;
    for (int i = 0; i < p->n; ++i) {
        mp64_v *v = &p->sketches[i];
        size_t rank = 0;
        for (size_t j = 0; j < v->n; ++j) {
            while (p->keys[rank] < (v->a[j] >> 32)) ++rank;
            v->a[j] = ((uint64_t)rank << 32) | (uint32_t)v->a[j];
        }
    }
    return 0;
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
    return compact_keys(p);
}

static int align_one(mp_ntdb_t *target, panel_t *panel, const mp_mapopt_t *opt)
{
    mp_idx_t idx = {0};
    mp64_v *pairs = panel->pairs;
    mp_idxopt_init(&idx.opt);
    idx.opt.min_aa_len = 10;
    idx.nt = target;
    idx.bo = mp_idx_boff(target, idx.opt.bbit, &idx.n_block);
    if (!idx.bo) return 1;
    if ((uint64_t)target->l_seq > panel->seq_cap) {
        uint8_t *grown = realloc(panel->seq, target->l_seq);
        if (!grown) { free(idx.bo); return 1; }
        panel->seq = grown;
        panel->seq_cap = target->l_seq;
    }
    uint8_t *seq = panel->seq;
    // mp_sketch_nt4 sorts and deduplicates. Block numbers on the two
    // strands are disjoint, with forward blocks ordered before reverse.
    for (int rev = 0; rev < 2; ++rev) {
        int64_t len = mp_ntseq_get(target, 0, 0, -1, rev, seq);
        if (len != target->l_seq) { free(idx.bo); return 1; }
        mp_sketch_nt4(NULL, seq, len, idx.opt.min_aa_len, idx.opt.kmer,
                      idx.opt.mod_bit, idx.opt.bbit, idx.bo[rev], &pairs[rev]);
    }
    size_t n = pairs[0].n + pairs[1].n;
    if (n > panel->block_cap) {
        uint32_t *grown = realloc(panel->blocks, n * sizeof(*grown));
        if (!grown) { free(idx.bo); return 1; }
        panel->blocks = grown;
        panel->block_cap = n;
    }
    idx.ki = panel->prefix;
    idx.kb = panel->blocks;
    // Merge both sorted strands with the sorted panel. Every queried
    // interval, including empty ones, is overwritten for each new target.
    size_t cursor[2] = {0}, rank = 0;
    idx.ki[0] = 0;
    for (size_t j = 0; j < n; ++j) {
        int rev = cursor[0] == pairs[0].n ||
            (cursor[1] < pairs[1].n &&
             pairs[1].a[cursor[1]] < pairs[0].a[cursor[0]]);
        uint64_t pair = pairs[rev].a[cursor[rev]++];
        uint32_t key = pair >> 32;
        while (rank < panel->n_keys && panel->keys[rank] < key)
            idx.ki[++rank] = idx.n_kb;
        if (rank == panel->n_keys) break;
        if (panel->keys[rank] == key) idx.kb[idx.n_kb++] = (uint32_t)pair;
    }
    while (rank < panel->n_keys) idx.ki[++rank] = idx.n_kb;
    printf("##tipseek-target %s\n", target->ctg[0].name);
    puts("##gff-version 3");
    int64_t id = 0;
    for (int i = 0; i < panel->n; ++i) {
        mp_bseq1_t *q = &panel->queries[i];
        int n_reg = 0;
        mp_reg1_t *reg = NULL;
        const mp64_v *v = &panel->sketches[i];
        // No shared key means no initial anchors. Still run the stock
        // no-hit formatter, including when the panel has no seeds.
        for (size_t j = 0; j < v->n && idx.n_kb; ++j) {
            uint32_t key = v->a[j] >> 32;
            if (idx.ki[key] != idx.ki[key + 1]) {
                reg = ts_map(&idx, q->l_seq, q->seq, &n_reg, panel->buf, opt, q->name, v);
                break;
            }
        }
        ts_emit(&idx, opt, q, reg, n_reg, &panel->str, &id);
    }
    free(idx.bo);
    return ferror(stdout);
}

int main(int argc, char **argv)
{
    if (argc == 2 && !strcmp(argv[1], "--version")) {
        puts("tipseek-batch-v3 " MP_VERSION);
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
