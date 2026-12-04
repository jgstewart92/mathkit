/* Byte suffix ranks shared by the LZ4 and Zstandard matching algorithms. */
#ifndef MK_PACK_MATCH_H
#define MK_PACK_MATCH_H
#include <stdint.h>
#include <string.h>

/* Rank every suffix by stable counting sorts of two adjacent ranked prefixes.
   Shifted suffixes already occur in order of the second prefix; suffixes with
   a missing second half precede them. sa, rank, next and shift hold n entries each; count holds at least max(n,256).
   Returns the active rank array (rank or next). The frame length fits in 30 bits. */
static inline uint32_t *mk_pk_match_suffix(const uint8_t *src, uint32_t n, uint32_t *sa,
                                         uint32_t *rank, uint32_t *next, uint32_t *shift,
                                         uint32_t *count)
{
    if (!n) return rank;
    memset(count, 0, 256 * sizeof *count);
    for (uint32_t i = 0; i < n; ++i) ++count[src[i]];
    uint32_t sum = 0;
    for (unsigned i = 0; i < 256; ++i) {
        uint32_t freq = count[i]; count[i] = sum; sum += freq;
    }
    for (uint32_t i = 0; i < n; ++i) sa[count[src[i]]++] = i;
    uint32_t classes = 1;
    rank[sa[0]] = 0;
    for (uint32_t i = 1; i < n; ++i) {
        classes += src[sa[i]] != src[sa[i - 1]];
        rank[sa[i]] = classes - 1;
    }
    for (uint32_t width = 1; classes < n; width <<= 1) {
        uint32_t k = 0;
        for (uint32_t i = n - width; i < n; ++i) shift[k++] = i;
        for (uint32_t i = 0; i < n; ++i) if (sa[i] >= width) shift[k++] = sa[i] - width;
        memset(count, 0, classes * sizeof *count);
        for (uint32_t i = 0; i < n; ++i) ++count[rank[i]];
        sum = 0;
        for (uint32_t i = 0; i < classes; ++i) {
            uint32_t freq = count[i]; count[i] = sum; sum += freq;
        }
        for (uint32_t i = 0; i < n; ++i) {
            uint32_t pos = shift[i];
            sa[count[rank[pos]]++] = pos;
        }
        classes = 1;
        next[sa[0]] = 0;
        for (uint32_t i = 1; i < n; ++i) {
            uint32_t a = sa[i-1], b = sa[i];
            uint32_t ra = a + width < n ? rank[a + width] + 1 : 0;
            uint32_t rb = b + width < n ? rank[b + width] + 1 : 0;
            classes += rank[a] != rank[b] || ra != rb;
            next[b] = classes - 1;
        }
        uint32_t *swap = rank; rank = next; next = swap;
    }
    return rank;
}

#endif
