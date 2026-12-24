/* Included once by the V5 single-threaded driver in map.c. One immutable
 * protein panel per process. A target view always reuses contig number 0. */
typedef struct {
    const char *seq;
    int32_t len, kmer;
    mp64_v sketch;
} ts_query_t;

typedef struct {
    int valid;
    int64_t start, end;
    mp64_v sketch;
} ts_region_t;

static ts_query_t ts_queries[64];
static ts_region_t ts_regions[2];
static mp64_v ts_matches;
static uint8_t *ts_bases;
static size_t ts_capacity;
uint64_t ts_cache[4];

void ts_new_target(void)
{
    ts_regions[0].valid = ts_regions[1].valid = 0;
}

void ts_release(void)
{
    for (int i = 0; i < 64; ++i) free(ts_queries[i].sketch.a);
    for (int i = 0; i < 2; ++i) free(ts_regions[i].sketch.a);
    free(ts_matches.a);
    free(ts_bases);
}

static const mp64_v *ts_protein(const char *aa, int32_t len, int32_t kmer)
{
    /* Pointer identity is stable until release_panel. Collisions only evict. */
    ts_query_t *slot = &ts_queries[((uintptr_t)aa >> 4) % 64];
    if (slot->seq == aa && slot->len == len && slot->kmer == kmer) {
        ++ts_cache[0];
    } else {
        ++ts_cache[1];
        mp_sketch_prot(NULL, aa, len, kmer, 0, &slot->sketch);
        if (slot->sketch.n > 1)
            radix_sort_mp64(slot->sketch.a, slot->sketch.a + slot->sketch.n);
        slot->seq = aa;
        slot->len = len;
        slot->kmer = kmer;
    }
    return &slot->sketch;
}

static const mp64_v *ts_interval(const mp_idx_t *mi, int vid, int64_t as,
                                 int64_t ae, int32_t kmer)
{
    /* kmer and min_aa_len are fixed for the lifetime of the driver. */
    assert(vid == 0 || vid == 1);
    ts_region_t *slot = &ts_regions[vid];
    if (slot->valid && slot->start == as && slot->end == ae) {
        ++ts_cache[2];
    } else {
        ++ts_cache[3];
        if ((size_t)(ae - as) > ts_capacity) {
            ts_capacity = ae - as;
            ts_bases = krealloc(NULL, ts_bases, ts_capacity);
        }
        int64_t len = mi->nt->ctg[0].len;
        int64_t n = mp_ntseq_get(mi->nt, 0, vid ? len - ae : as,
                                 vid ? len - as : ae, vid, ts_bases);
        mp_sketch_nt4(NULL, ts_bases, n, mi->opt.min_aa_len, kmer, 0, 0, 0, &slot->sketch);
        slot->valid = 1;
        slot->start = as;
        slot->end = ae;
    }
    return &slot->sketch;
}

/* Both inputs are sorted by (seed,position). Intersect equal-key runs,
 * retaining all multiplicities and miniprot's original max_ava cutoff. */
static uint64_t *ts_refine_anchors(void *km, const mp_idx_t *mi, const mp_mapopt_t *opt,
                                   const char *aa, int32_t len, int vid,
                                   int64_t as, int64_t ae, int64_t *count)
{
    const mp64_v *t = ts_interval(mi, vid, as, ae, opt->kmer2);
    const mp64_v *q = ts_protein(aa, len, opt->kmer2);
    ts_matches.n = 0;
    size_t i = 0, j = 0;
    while (i < t->n && j < q->n) {
        uint32_t x = t->a[i] >> 32, y = q->a[j] >> 32;
        if (x < y) { ++i; continue; }
        if (x > y) { ++j; continue; }
        size_t b = i, c = j;
        do { ++i; } while (i < t->n && t->a[i] >> 32 == x);
        do { ++j; } while (j < q->n && q->a[j] >> 32 == x);
        if ((uint64_t)(i - b) * (j - c) > opt->max_ava) continue;
        for (size_t u = b; u < i; ++u)
            for (size_t v = c; v < j; ++v)
                kv_push(uint64_t, NULL, ts_matches, (t->a[u] << 32) | (uint32_t)q->a[v]);
    }
    /* mp_chain takes ownership and may relocate or free this array. */
    *count = ts_matches.n;
    uint64_t *a = Kmalloc(km, uint64_t, ts_matches.n);
    if (ts_matches.n) memcpy(a, ts_matches.a, ts_matches.n * sizeof(*a));
    return a;
}
