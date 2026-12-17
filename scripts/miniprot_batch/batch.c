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

static int align_one(mp_ntdb_t *target, const char *queries, const mp_mapopt_t *opt)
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
    int rc = mp_map_file(&idx, queries, opt, 1);
    free(idx.ki);
    free(idx.kb);
    free(idx.bo);
    return rc;
}

int main(int argc, char **argv)
{
    if (argc == 2 && !strcmp(argv[1], "--version")) {
        puts("tipseek-batch-v1 " MP_VERSION);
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
    if (!all || !all->n_ctg) return 2;
    for (int i = 0; i < all->n_ctg; ++i) {
        // Views keep the absolute packed-sequence offset but expose only
        // contig 0 to miniprot, including for odd base offsets.
        mp_ntdb_t view = *all;
        view.n_ctg = 1;
        view.ctg = all->ctg + i;
        view.l_seq = view.ctg->len;
        if (!view.l_seq || align_one(&view, argv[3], &opt)) return 1;
    }
    mp_ntseq_destroy(all);
    return fflush(stdout) || ferror(stdout);
}
