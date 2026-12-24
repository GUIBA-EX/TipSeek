#define _POSIX_C_SOURCE 200809L
// TipSeek batch driver for miniprot 0.18. Each target has its own block
// coordinates, score thresholds, secondary ranking and GFF numbering.
#include <stdlib.h>
#include <string.h>
#include <limits.h>
#include "mppriv.h"
#include <time.h>

// Optional counters travel in a separate trailer, never in candidate GFFs.
static int profiling;
static uint64_t prepare_ns, sketch_ns, lookup_ns, map_ns, emit_ns;
static uint64_t queries, hits, sparse_targets;
static inline uint64_t now_ns(void)
{
    if (!profiling) return 0;
    struct timespec t;
    if (clock_gettime(CLOCK_MONOTONIC, &t)) return 0;
    return (uint64_t)t.tv_sec * 1000000000 + t.tv_nsec;
}

#ifdef TS_V5
uint64_t ts_now_ns(void) { return now_ns(); }
extern uint64_t ts_phase_ns[4];
extern uint64_t ts_cache[4];
void ts_new_target(void);
void ts_release(void);
#endif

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
    size_t *offset;
    int *owners;
    uint8_t *active;
} panel_t;

static void release_panel(panel_t *p)
{
    for (int i = 0; i < p->n; ++i) {
        free(p->queries[i].name);
        free(p->queries[i].seq);
        free(p->queries[i].comment);
        if (p->sketches) free(p->sketches[i].a);
    }
    free(p->offset);
    free(p->owners);
    free(p->active);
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

// One entry per distinct (query, compact key). Never change the sketches
// used for mapping: duplicate seed occurrences affect anchor thresholds.
static int index_queries(panel_t *p)
{
    if (!p->n_keys || p->n < 4) return 0;
    p->offset = calloc(p->n_keys + 1, sizeof(*p->offset));
    p->active = calloc(p->n, 1);
    if (!p->offset || !p->active) return 1;
    for (int i = 0; i < p->n; ++i) {
        const mp64_v *v = &p->sketches[i];
        for (size_t j = 0; j < v->n; ++j) {
            size_t key = v->a[j] >> 32;
            if (!j || key != (v->a[j - 1] >> 32)) ++p->offset[key + 1];
        }
    }
    for (size_t j = 1; j <= p->n_keys; ++j) p->offset[j] += p->offset[j - 1];
    p->owners = malloc(p->offset[p->n_keys] * sizeof(*p->owners));
    if (!p->owners) return 1;
    // Use the prefix buffer as insertion cursors before the first target.
    for (size_t j = 0; j < p->n_keys; ++j) p->prefix[j] = p->offset[j];
    for (int i = 0; i < p->n; ++i) {
        const mp64_v *v = &p->sketches[i];
        for (size_t j = 0; j < v->n; ++j) {
            size_t key = v->a[j] >> 32;
            if (!j || key != (v->a[j - 1] >> 32)) p->owners[p->prefix[key]++] = i;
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
    if (p->n <= 0) return 1;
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
    return compact_keys(p) || index_queries(p);
}

static int align_one(mp_ntdb_t *target, panel_t *panel, const mp_mapopt_t *opt)
{
    uint64_t t = now_ns();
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
    sketch_ns += now_ns() - t;
    t = now_ns();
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
    // Dense targets retain the V3 per-query scan. For sparse targets mark
    // exactly those queries sharing a key while merging both strands.
    int sparse = panel->active && n && n <= panel->n_keys / 2;
    if (sparse) {
        ++sparse_targets;
        memset(panel->active, 0, (unsigned)panel->n);
    }
    for (size_t j = 0; j < n; ++j) {
        int rev = cursor[0] == pairs[0].n ||
            (cursor[1] < pairs[1].n &&
             pairs[1].a[cursor[1]] < pairs[0].a[cursor[0]]);
        uint64_t pair = pairs[rev].a[cursor[rev]++];
        uint32_t key = pair >> 32;
        while (rank < panel->n_keys && panel->keys[rank] < key)
            idx.ki[++rank] = idx.n_kb;
        if (rank == panel->n_keys) break;
        if (panel->keys[rank] == key) {
            if (sparse && idx.ki[rank] == idx.n_kb)
                for (size_t x = panel->offset[rank]; x < panel->offset[rank + 1]; ++x)
                    panel->active[panel->owners[x]] = 1;
            idx.kb[idx.n_kb++] = (uint32_t)pair;
        }
    }
    while (rank < panel->n_keys) idx.ki[++rank] = idx.n_kb;
    lookup_ns += now_ns() - t;
    queries += panel->n;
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
        int shared = sparse && panel->active[i];
        if (!sparse && idx.n_kb) {
            for (size_t j = 0; j < v->n; ++j) {
                uint32_t key = v->a[j] >> 32;
                if (idx.ki[key] != idx.ki[key + 1]) { shared = 1; break; }
            }
        }
        if (shared) {
            ++hits;
            t = now_ns();
            reg = ts_map(&idx, q->l_seq, q->seq, &n_reg, panel->buf, opt, q->name, v);
            map_ns += now_ns() - t;
        }
        t = now_ns();
        ts_emit(&idx, opt, q, reg, n_reg, &panel->str, &id);
        emit_ns += now_ns() - t;
    }
    free(idx.bo);
    return ferror(stdout);
}

int main(int argc, char **argv)
{
    if (argc == 2 && !strcmp(argv[1], "--version")) {
#ifdef TS_V5
        puts("tipseek-batch-v5 " MP_VERSION);
#else
        puts("tipseek-batch-v4 " MP_VERSION);
#endif
        return 0;
    }
    profiling = argc == 5 && !strcmp(argv[4], "--profile") && !strcmp(argv[2], "-");
    if (argc != 4 && !profiling) return 2;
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
    uint64_t start = now_ns();
    int failed = !all->n_ctg || prepare_panel(&panel, argv[3]);
    prepare_ns = now_ns() - start;
    for (int i = 0; !failed && i < all->n_ctg; ++i) {
        // Views keep the absolute packed-sequence offset but expose only
        // contig 0 to miniprot, including for odd base offsets.
        mp_ntdb_t view = *all;
        view.n_ctg = 1;
        view.ctg = all->ctg + i;
        view.l_seq = view.ctg->len;
#ifdef TS_V5
        ts_new_target();
#endif
        failed = !view.l_seq || align_one(&view, &panel, &opt);
    }
#ifdef TS_V5
    ts_release();
#endif
    release_panel(&panel);
    mp_ntseq_destroy(all);
    if (failed) return 1;
    if (profiling) printf("##tipseek-profile %llu %llu %llu %llu %llu %llu %llu %llu",
        (unsigned long long)prepare_ns, (unsigned long long)sketch_ns,
        (unsigned long long)lookup_ns, (unsigned long long)map_ns,
        (unsigned long long)emit_ns, (unsigned long long)queries,
        (unsigned long long)hits, (unsigned long long)sparse_targets);
#ifdef TS_V5
    if (profiling)
        for (int i = 0; i < 4; ++i) printf(" %llu", (unsigned long long)ts_phase_ns[i]);
    if (profiling)
        for (int i = 0; i < 4; ++i) printf(" %llu", (unsigned long long)ts_cache[i]);
#endif
    if (profiling) putchar('\n');
    if (!strcmp(argv[2], "-")) puts("##tipseek-batch-end");
    return fflush(stdout) || ferror(stdout);
}
