/* unit_test.c -- unit tests for the pure primitives in scripts/l1_pipeline.c.
 *
 * We #include the implementation directly (with -DL1_NO_MAIN so its main() is
 * excluded) to reach its `static` functions without duplicating code. Build:
 *
 *   cc -O2 -DL1_NO_MAIN -D_FILE_OFFSET_BITS=64 -I../scripts \
 *      -o unit_test unit_test.c -lm
 *
 * (the Makefile `test` target does this for you). Exit non-zero on first failure.
 */
#include "l1_pipeline.c"

#include <stdio.h>

static int g_fail = 0, g_pass = 0;
#define CHECK(cond, ...) do { \
    if (cond) { g_pass++; } \
    else { g_fail++; fprintf(stderr, "FAIL %s:%d: ", __FILE__, __LINE__); \
           fprintf(stderr, __VA_ARGS__); fprintf(stderr, "\n"); } \
} while (0)

/* ---- helpers ---- */
static size_t kmers_of(const char *s, int k, uint64_t *out, size_t cap) {
    return genome_kmers((const uint8_t *)s, strlen(s), k, out, cap);
}

/* ================= k-mer extraction / canonicalization ================= */
static void test_genome_kmers(void) {
    uint64_t buf[256];

    /* too-short sequence -> zero k-mers */
    CHECK(kmers_of("ACGT", 5, buf, 256) == 0, "k>len should yield 0 kmers");

    /* exactly-k-length sequence -> exactly 1 distinct k-mer */
    CHECK(kmers_of("ACGTA", 5, buf, 256) == 1, "len==k should yield 1 distinct kmer");

    /* canonical form: a sequence and its reverse-complement share the SAME
     * canonical k-mer set (that's the whole point of canonicalization). */
    uint64_t a[256], b[256];
    size_t na = kmers_of("ACGTTGCA", 5, a, 256);       /* palindrome-ish */
    size_t nb = kmers_of("TGCAACGT", 5, b, 256);       /* revcomp of above */
    CHECK(na == nb, "fwd and revcomp must have equal distinct-kmer counts (%zu vs %zu)", na, nb);
    /* both are sorted+uniq'd, so a byte compare of the arrays proves set-equality */
    CHECK(na > 0 && memcmp(a, b, na * sizeof(uint64_t)) == 0,
          "fwd and revcomp must produce the SAME canonical kmer set");

    /* output is sorted and unique (genome_kmers post-sorts+dedups) */
    size_t n = kmers_of("AAAAAAAAAA", 3, buf, 256);     /* all identical kmers */
    CHECK(n == 1, "homopolymer should collapse to 1 distinct kmer, got %zu", n);

    /* N / non-ACGT breaks runs: "ACGTNACGT" with k=5 has no run of length>=5 */
    CHECK(kmers_of("ACGTNACGT", 5, buf, 256) == 0, "N should break the k-mer run");
    CHECK(kmers_of("ACGTNACGTA", 5, buf, 256) == 1, "second run of len>=k should yield kmers");
}

/* ================= n_fraction (completeness gate input) ================= */
static void test_n_fraction(void) {
    init_lut();
    CHECK(n_fraction((const uint8_t *)"ACGT", 4) == 0.0, "all-ACGT -> 0 N-fraction");
    CHECK(n_fraction((const uint8_t *)"NNNN", 4) == 1.0, "all-N -> 1.0 N-fraction");
    double h = n_fraction((const uint8_t *)"ACNN", 4);
    CHECK(h > 0.49 && h < 0.51, "half-N -> ~0.5, got %f", h);
    CHECK(n_fraction((const uint8_t *)"", 0) == 1.0, "empty -> 1.0 (treated as all-missing)");
}

/* ================= month_bucket (date-partition key parsing) ================= */
static void test_month_bucket(void) {
    /* GISAID-style header: name|date|... ; date = YYYY-MM-DD ; bucket = year*12 + (month-1) */
    CHECK(month_bucket("hCoV-19/x|2021-01-15|foo") == 2021 * 12 + 0, "2021-01 -> 2021*12+0");
    CHECK(month_bucket("x|2020-12-31|y") == 2020 * 12 + 11, "2020-12 -> 2020*12+11");
    /* undated / unparseable -> -1 (shared bucket) */
    CHECK(month_bucket("no-pipe-here") == -1, "no '|' -> -1");
    CHECK(month_bucket("x|notadate|y") == -1, "non-numeric date -> -1");
    CHECK(month_bucket("x|2021-13-01|y") == -1, "month>12 -> -1");
    CHECK(month_bucket("x|2021-00-01|y") == -1, "month 0 -> -1");
}

/* ================= Count-Min sketch (admission frequency table) ================= */
static void test_cms(void) {
    cms_t c; cms_init(&c);
    /* a never-inserted key reads df==0 (the "singleton" signal admission relies on) */
    CHECK(cms_query(&c, 0x1234567ULL) == 0, "unseen key -> df 0");
    cms_inc(&c, 0x1234567ULL);
    CHECK(cms_query(&c, 0x1234567ULL) >= 1, "after one inc, df >= 1");
    for (int i = 0; i < 41; i++) cms_inc(&c, 0x1234567ULL);
    CHECK(cms_query(&c, 0x1234567ULL) >= 42, "count-min never under-counts");
    free(c.t);
}

/* ================= MinHash + Jaccard (novelty distance) ================= */
static void test_minhash_jaccard(void) {
    init_lut();
    int m = 64;
    uint64_t salts[64], s = 0x123456789ABCDEFULL;
    for (int i = 0; i < m; i++) { s ^= s << 13; s ^= s >> 7; s ^= s << 17; salts[i] = s | 1ULL; }

    uint64_t ka[256], kb[256], ska[64], skb[64];
    /* identical sequences -> identical sketches -> Jaccard 1.0 */
    size_t na = kmers_of("ACGTACGTACGTACGTACGTACGT", 7, ka, 256);
    minhash_from_kmers(ka, na, m, salts, ska);
    minhash_from_kmers(ka, na, m, salts, skb);
    CHECK(jaccard(ska, skb, m) == 1.0, "identical inputs -> Jaccard 1.0");

    /* a totally different sequence -> estimated Jaccard well below 1 */
    size_t nb = kmers_of("TTTTAAAACCCCGGGGTTTTAAAACCCC", 7, kb, 256);
    minhash_from_kmers(kb, nb, m, salts, skb);
    double j = jaccard(ska, skb, m);
    CHECK(j < 0.9, "disjoint-ish inputs -> Jaccard < 0.9, got %f", j);
    CHECK(j >= 0.0 && j <= 1.0, "Jaccard estimate must be in [0,1], got %f", j);

    /* The hash itself is pinned: (kmer * salt), then h ^= h >> 29, bottom value per salt. */
    int same = 1;
    for (int h = 0; h < m; h++) {
        uint64_t lo = ~0ULL;
        for (size_t z = 0; z < na; z++) { uint64_t x = ka[z] * salts[h]; x ^= x >> 29; if (x < lo) lo = x; }
        if (ska[h] != lo) same = 0;
    }
    CHECK(same, "a sketch with no all-A k-mer is the plain multiply-shift bottom value");
}

/* The all-A k-mer has canonical code 0, and a multiply leaves 0 at 0 under every salt: the
 * smallest hash there is, in every slot. Two unrelated genomes that each hold a run of k A
 * (or k T, the same canonical k-mer) then shared a whole sketch. */
static void test_minhash_all_a_kmer(void) {
    init_lut();
    enum { M = 64, K = 7 };
    uint64_t salts[M], s = 0x123456789ABCDEFULL;
    for (int i = 0; i < M; i++) { s ^= s << 13; s ^= s >> 7; s ^= s << 17; salts[i] = s | 1ULL; }

    uint64_t ka[256], kb[256], ska[M], skb[M];
    size_t na = kmers_of("GCATCGGATCCGTACGAAAAAAAGCTTGCATGCCTGCAGGTC", K, ka, 256);
    size_t nb = kmers_of("CTGACCTGGTTTTTTTCGCGTATAGCGGCTCTAAGTCCGACT", K, kb, 256);
    CHECK(na > 1 && ka[0] == 0, "a run of k A is the k-mer with code 0");
    CHECK(nb > 1 && kb[0] == 0, "a run of k T is the same canonical k-mer");
    minhash_from_kmers(ka, na, M, salts, ska);
    minhash_from_kmers(kb, nb, M, salts, skb);
    int zeros = 0;
    for (int h = 0; h < M; h++) if (ska[h] == 0 || skb[h] == 0) zeros++;
    CHECK(zeros == 0, "the all-A k-mer must not be the bottom value of every hash (%d slots are 0)", zeros);
    double j = jaccard(ska, skb, M);
    CHECK(j < 0.5, "two unrelated sequences sharing only a poly-A run -> Jaccard < 0.5, got %f", j);

    /* It still counts as one shared k-mer: a set that holds it is not the set without it. */
    uint64_t skc[M];
    minhash_from_kmers(ka + 1, na - 1, M, salts, skc);
    int moved = 0;
    for (int h = 0; h < M; h++) { if (ska[h] != skc[h]) moved++; CHECK(ska[h] <= skc[h], "a superset's bottom value is no larger"); }
    CHECK(moved < M, "the all-A k-mer wins some slots at most, not all (%d of %d)", moved, M);
}

/* ================= binomial-ish sanity: warmup outlier math is elsewhere ================= */

/* ================= promoted-set band index (growth) ================= */
/* The index is open-addressed and both probe loops stop only at an empty slot, so a full
 * table makes the next lookup of an absent key spin forever. It must therefore grow. Start
 * from a 4-slot table and insert far more keys than it holds: every key must still be found,
 * an absent key must still return NULL (rather than hang), and the id lists must survive
 * the rehash intact. Against the unpatched code this test does not fail, it hangs. */
static void test_pset_band_index_grows(void) {
    enum { N = 1000 };
    pset_t p;
    pset_init(&p, 8, 2);                       /* 4 buckets, deliberately tiny */
    CHECK(p.nbuk == 4, "pset_init honours log2buk (got %llu)", (unsigned long long)p.nbuk);

    for (int i = 0; i < N; i++) bucket_add(&p, (uint64_t)i * 0x9E3779B97F4A7C15ULL, i);

    CHECK(p.nbuk >= 2 * N, "table grew to hold %d keys at <=1/2 load (nbuk=%llu)",
          N, (unsigned long long)p.nbuk);
    CHECK(p.nused == N, "every distinct key took a slot (nused=%llu)",
          (unsigned long long)p.nused);

    int found = 0, right_id = 0;
    for (int i = 0; i < N; i++) {
        bucket_t *b = bucket_find(&p, (uint64_t)i * 0x9E3779B97F4A7C15ULL);
        if (b) { found++; if (b->n == 1 && b->ids[0] == i) right_id++; }
    }
    CHECK(found == N, "every key is still findable after the rehash (%d of %d)", found, N);
    CHECK(right_id == N, "each bucket kept its own id list (%d of %d)", right_id, N);

    /* The whole point: an absent key terminates instead of spinning. */
    CHECK(bucket_find(&p, 0xDEADBEEFCAFEF00DULL) == NULL, "an absent key returns NULL");

    /* Repeated keys share one bucket and do not consume extra slots. */
    uint64_t before = p.nused;
    bucket_add(&p, 0x9E3779B97F4A7C15ULL, 4242);          /* same key as i == 1 */
    CHECK(p.nused == before, "a repeated key takes no new slot");
    bucket_t *b = bucket_find(&p, 0x9E3779B97F4A7C15ULL);
    CHECK(b && b->n == 2 && b->ids[1] == 4242, "a repeated key appends to its id list");

    pset_free(&p);
}

/* ================= exact-duplicate set (--dedup) ================= */
static void test_dedup_set(void) {
    dset_t d; dset_init(&d);
    uint64_t a, b, a2, b2;
    seq_hash128((const uint8_t *)"ACGTACGTACGT", 12, &a, &b);
    seq_hash128((const uint8_t *)"ACGTACGTACGT", 12, &a2, &b2);
    CHECK(a == a2 && b == b2, "the same bytes hash the same");
    CHECK(b != 0, "the second word is never 0, which marks an empty slot");
    CHECK(dset_add(&d, a, b) == 1, "a first copy is new");
    CHECK(dset_add(&d, a, b) == 0, "a second copy is a duplicate");

    /* a change in the tail bytes, and a strict prefix, are different sequences */
    seq_hash128((const uint8_t *)"ACGTACGTACGA", 12, &a2, &b2);
    CHECK(a != a2 || b != b2, "a last-base change changes the hash");
    seq_hash128((const uint8_t *)"ACGTACGT", 8, &a2, &b2);
    CHECK(a != a2 || b != b2, "a prefix is not the same sequence");
    seq_hash128((const uint8_t *)"", 0, &a2, &b2);
    CHECK(dset_add(&d, a2, b2) == 1 && dset_add(&d, a2, b2) == 0, "empty sequences collapse too");

    /* growth: far past the initial 4096 slots, nothing is lost and nothing is invented */
    enum { N = 20000 };
    int fresh = 0, again = 0;
    char buf[32];
    for (int i = 0; i < N; i++) {
        int n = snprintf(buf, sizeof buf, "seq%d", i);
        seq_hash128((const uint8_t *)buf, (size_t)n, &a2, &b2);
        fresh += dset_add(&d, a2, b2);
    }
    for (int i = 0; i < N; i++) {
        int n = snprintf(buf, sizeof buf, "seq%d", i);
        seq_hash128((const uint8_t *)buf, (size_t)n, &a2, &b2);
        again += dset_add(&d, a2, b2);
    }
    CHECK(fresh == N, "every distinct sequence is new once (%d of %d)", fresh, N);
    CHECK(again == 0, "and a duplicate ever after (%d re-added)", again);
    CHECK(2 * d.n <= d.cap, "the set stays at most half full (n=%llu cap=%llu)",
          (unsigned long long)d.n, (unsigned long long)d.cap);
    free(d.k);
}

/* ================= --no-month-partition ================= */
static void test_month_switch(void) {
    opt_month = 1;
    CHECK(L1_MONTH("x|2021-01-15|y") == 2021 * 12, "partition on: the header's month");
    opt_month = 0;
    CHECK(L1_MONTH("x|2021-01-15|y") == -1, "partition off: one shared bucket");
    CHECK(L1_MONTH("no-pipe") == -1, "partition off: undated is the same bucket");
    opt_month = 1;
}

/* ================= promoted records remember their ordinal (--emit-by-record) ============ */
static void test_pset_keeps_ordinals(void) {
    enum { M = 16, N = 3000 };                 /* past the initial capacity of 1024 */
    pset_t p; pset_init(&p, M, 10);
    uint64_t sk[M];
    for (int i = 0; i < N; i++) {
        for (int j = 0; j < M; j++) sk[j] = (uint64_t)i * 1000003ULL + (uint64_t)j;
        pset_add(&p, -1, sk, 1, M, NULL, (long)i * 7);
    }
    int right = 0;
    for (int i = 0; i < N; i++) if (p.recs[i] == (long)i * 7) right++;
    CHECK(p.n == N && right == N, "every ordinal survives the reallocations (%d of %d)", right, N);
    pset_free(&p);
}

int main(void) {
    init_lut();
    test_genome_kmers();
    test_n_fraction();
    test_month_bucket();
    test_cms();
    test_minhash_jaccard();
    test_minhash_all_a_kmer();
    test_pset_band_index_grows();
    test_dedup_set();
    test_month_switch();
    test_pset_keeps_ordinals();

    fprintf(stderr, "\nunit_test: %d passed, %d failed\n", g_pass, g_fail);
    return g_fail ? 1 : 0;
}
