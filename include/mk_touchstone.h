/* Touchstone 1.1 (including the original single-resistance option) and 2.0.
   IBIS Open Forum, Touchstone File Format Specification, 2009, pp. 4-26;
   2024 edition, pp. 6-10 and 13-19 for the 1.1 rules. Network entries are the
   file's raw parameter values, indexed [frequency][response][stimulus]. S is
   referenced to the indicated positive real resistances. Legacy Z/Y/H/G use
   file normalization, while version 2 values have physical units. Angles are
   degrees and dB denotes 20 log10 of amplitude. All frequencies in memory are Hz. */
#ifndef MK_TOUCHSTONE_H
#define MK_TOUCHSTONE_H
#include <complex.h>
#include <float.h>
#include <limits.h>
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

typedef enum { MK_TS_V11 = 11, MK_TS_V20 = 20 } mk_ts_version;
typedef enum { MK_TS_RI, MK_TS_MA, MK_TS_DB } mk_ts_format;
typedef enum { MK_TS_HZ, MK_TS_KHZ, MK_TS_MHZ, MK_TS_GHZ } mk_ts_unit;
typedef struct { char kind; size_t port, other; } mk_ts_mode; /* S, D or C; one-based physical ports */
typedef struct {
    size_t ports, frequencies, noise_skipped;
    char parameter; /* S, Y, Z, H or G */
    mk_ts_version version;
    mk_ts_format format;
    mk_ts_unit unit;
    double *reference, *hz;
    double complex *matrix;
    mk_ts_mode *mode; /* NULL for single-ended; otherwise one descriptor per matrix axis */
} mk_touchstone;

static inline void mk_touchstone_free(mk_touchstone *d)
{
    if (d) {
        free(d->reference);
        free(d->hz);
        free(d->matrix);
        free(d->mode);
        *d = (mk_touchstone){0};
    }
}

typedef struct { const char *s; size_t n; int bol; } mk_ts_word_;
typedef struct {
    const char *start, *next;
    char *number;
    int ignore_option;
    mk_ts_word_ w;
} mk_ts_lexer_;

static inline int mk_ts_digit_(char c) { return c >= '0' && c <= '9'; }
static inline int mk_ts_nl_(char c) { return c == '\r' || c == '\n'; }
static inline int mk_ts_space_(char c) { return c == ' ' || c == '\t' || mk_ts_nl_(c); }
static inline char mk_ts_upper_(char c) { return c >= 'a' && c <= 'z' ? (char)(c - 'a' + 'A') : c; }

static inline void mk_ts_next_(mk_ts_lexer_ *q)
{
    const char *p = q->next;
    int bol = p == q->start;
    for (;;) {
        while (mk_ts_space_(*p)) {
            if (mk_ts_nl_(*p)) bol = 1;
            ++p;
        }
        if (*p != '!' && !(q->ignore_option && bol && *p == '#')) break;
        while (*p && !mk_ts_nl_(*p)) ++p;
    }
    q->w.s = p;
    if (*p == '[') {
        ++p;
        while (*p && *p != ']' && !mk_ts_nl_(*p)) ++p;
        if (*p == ']') ++p;
    } else if (*p == '#') {
        ++p;
    } else {
        while (*p && *p != '!' && !mk_ts_space_(*p)) ++p;
    }
    q->w.n = (size_t)(p - q->w.s);
    q->w.bol = bol || !q->w.n;
    q->next = p;
}

static inline int mk_ts_is_(mk_ts_word_ w, const char *s)
{
    size_t n = strlen(s);
    if (w.n != n) return 0;
    for (size_t i = 0; i < n; ++i)
        if (mk_ts_upper_(w.s[i]) != mk_ts_upper_(s[i])) return 0;
    return 1;
}

static inline int mk_ts_count_(mk_ts_word_ w, size_t *v)
{
    size_t n = 0;
    for (size_t i = 0; i < w.n; ++i) {
        unsigned d = (unsigned)(w.s[i] - '0');
        if (d > 9 || n > (SIZE_MAX - d) / 10) return 0;
        n = n * 10 + d;
    }
    *v = n;
    return n != 0;
}

/* Apply the unit's decimal exponent BEFORE the single binary64 rounding, even
   when the frequency in the file's unit is below the smallest binary64. */
static inline int mk_ts_number_(mk_ts_lexer_ *q, int shift, double *v)
{
    const char *s = q->w.s, *end = s + q->w.n, *p = s;
    if (p != end && (*p == '-' || *p == '+')) ++p;
    const char *digits = p;
    while (p != end && mk_ts_digit_(*p)) ++p;
    int any = p != digits;
    if (p != end && *p == '.') {
        digits = ++p;
        while (p != end && mk_ts_digit_(*p)) ++p;
        any |= p != digits;
    }
    if (!any) return 0;
    const char *mantend = p;
    long exponent = 0;
    if (p != end && (*p == 'E' || *p == 'e')) {
        const char *e = ++p;
        if (p != end && (*p == '-' || *p == '+')) ++p;
        digits = p;
        while (p != end && mk_ts_digit_(*p)) ++p;
        if (p == digits) return 0;
        exponent = strtol(e, NULL, 10);
    }
    if (p != end) return 0;
#if defined(MK_MUTATE) && MK_MUTATE == 2166
    shift = 0;
#endif
    if (shift) {
        size_t n = (size_t)(mantend - s);
        memcpy(q->number, s, n);
        if (exponent > LONG_MAX - shift) exponent = LONG_MAX - shift;
        snprintf(q->number + n, 32, "e%ld", exponent + shift);
        s = q->number;
    }
    *v = strtod(s, NULL);
    if (!isfinite(*v)) return 0;
    mk_ts_next_(q);
    return 1;
}

static inline int mk_ts_options_(mk_ts_lexer_ q, mk_touchstone *d)
{
    static const char *const units[] = {"Hz", "kHz", "MHz", "GHz"};
    static const char *const fmts[] = {"RI", "MA", "DB"};
    size_t refs = 0;
    unsigned seen = 0;
    d->format = MK_TS_MA;
    d->unit = MK_TS_GHZ;
    d->parameter = 'S';
    d->reference[0] = 50.0;
    mk_ts_next_(&q);
    while (!q.w.bol) {
        unsigned bit = 0;
        for (unsigned i = 0; i < 4; ++i)
            if (mk_ts_is_(q.w, units[i])) { d->unit = (mk_ts_unit)i; bit = 1; }
        for (unsigned i = 0; i < 3; ++i)
            if (mk_ts_is_(q.w, fmts[i])) { d->format = (mk_ts_format)i; bit = 2; }
        if (q.w.n == 1 && strchr("SYZHG", mk_ts_upper_(q.w.s[0]))) {
            d->parameter = mk_ts_upper_(q.w.s[0]);
            bit = 4;
        }
        if (mk_ts_is_(q.w, "R")) {
            bit = 8;
            mk_ts_next_(&q);
            while (!q.w.bol && (mk_ts_digit_(q.w.s[0]) || strchr(".+-", q.w.s[0]))) {
                if (refs == d->ports || !mk_ts_number_(&q, 0, &d->reference[refs]) ||
                    !(d->reference[refs] > 0)) return 0;
                ++refs;
            }
            if (!refs || (refs != 1 && (d->version != MK_TS_V11 || refs != d->ports || !q.w.bol))) return 0;
        } else {
            mk_ts_next_(&q);
        }
        if (!bit || (seen & bit)) return 0;
        seen |= bit;
    }
    if (refs <= 1)
        for (size_t k = 1; k < d->ports; ++k) d->reference[k] = d->reference[0];
    return d->ports == 2 || (d->parameter != 'H' && d->parameter != 'G');
}

static inline int mk_ts_descriptor_(mk_ts_word_ w, mk_ts_mode *m)
{
    if (w.n < 2) return 0;
    m->kind = mk_ts_upper_(*w.s++);
    --w.n;
    m->other = 0;
    if (m->kind == 'S') return mk_ts_count_(w, &m->port);
    const char *comma = (const char *)memchr(w.s, ',', w.n);
    if (!comma || (m->kind != 'C' && m->kind != 'D')) return 0;
    size_t first = (size_t)(comma - w.s);
    return mk_ts_count_((mk_ts_word_){w.s, first, 0}, &m->port) &&
           mk_ts_count_((mk_ts_word_){comma + 1, w.n - first - 1, 0}, &m->other);
}

static inline int mk_ts_modes_ok_(const mk_touchstone *d)
{
    if (!d->mode) return 1;
    if (d->parameter == 'H' || d->parameter == 'G') return 0;
    for (size_t i = 0; i < d->ports; ++i) {
        mk_ts_mode m = d->mode[i];
        if (!m.port || m.port > d->ports) return 0;
        if (m.kind == 'S') {
            if (m.other) return 0;
        } else if ((m.kind != 'D' && m.kind != 'C') || !m.other || m.other > d->ports || m.other == m.port ||
                   d->reference[m.port - 1] != d->reference[m.other - 1]) return 0;
        size_t partners = 0;
        for (size_t j = 0; j < d->ports; ++j) {
            if (j == i) continue;
            mk_ts_mode t = d->mode[j];
            if (t.port != m.port && t.other != m.port &&
                (!m.other || (t.port != m.other && t.other != m.other))) continue;
            if (m.kind == 'S' || t.kind == m.kind ||
                !((t.port == m.port && t.other == m.other) ||
                  (t.port == m.other && t.other == m.port))) return 0;
            ++partners;
        }
        if (partners != (size_t)(m.kind != 'S')) return 0;
    }
    return 1;
}

typedef struct { size_t frequencies, noise; int triangle, transpose, mixed; } mk_ts_head_;

static inline int mk_ts_header_(mk_ts_lexer_ *q, mk_touchstone *d, mk_ts_head_ *h)
{
    unsigned seen = 0;
    while (!mk_ts_is_(q->w, "[Network Data]")) {
        if (!q->w.bol || !q->w.n) return 0;
        mk_ts_word_ key = q->w;
        mk_ts_next_(q);
        unsigned bit;
        if (mk_ts_is_(key, "[Number of Frequencies]") || mk_ts_is_(key, "[Number of Noise Frequencies]")) {
            int noise = mk_ts_is_(key, "[Number of Noise Frequencies]");
            bit = noise ? 2 : 1;
            if (q->w.bol || (noise && d->ports != 2) || !mk_ts_count_(q->w, noise ? &h->noise : &h->frequencies)) return 0;
            mk_ts_next_(q);
        } else if (mk_ts_is_(key, "[Two-Port Data Order]")) {
            bit = 4;
            if (d->ports != 2 || q->w.bol) return 0;
            h->transpose = mk_ts_is_(q->w, "21_12");
            if (!h->transpose && !mk_ts_is_(q->w, "12_21")) return 0;
            mk_ts_next_(q);
        } else if (mk_ts_is_(key, "[Matrix Format]")) {
            bit = 8;
            if (q->w.bol) return 0;
            if (mk_ts_is_(q->w, "Lower")) h->triangle = -1;
            else if (mk_ts_is_(q->w, "Upper")) h->triangle = 1;
            else if (!mk_ts_is_(q->w, "Full")) return 0;
            mk_ts_next_(q);
        } else if (mk_ts_is_(key, "[Reference]")) {
            bit = 16;
            for (size_t k = 0; k < d->ports; ++k)
                if (!mk_ts_number_(q, 0, &d->reference[k]) || !(d->reference[k] > 0)) return 0;
        } else if (mk_ts_is_(key, "[Mixed-Mode Order]")) {
            bit = 32;
            h->mixed = 1;
            for (size_t k = 0; k < d->ports; ++k) {
                if (!mk_ts_descriptor_(q->w, &d->mode[k])) return 0;
                mk_ts_next_(q);
            }
        } else if (mk_ts_is_(key, "[Begin Information]")) {
            bit = 64;
            if (!q->w.bol) return 0;
            while (q->w.n && !(q->w.bol && mk_ts_is_(q->w, "[End Information]"))) mk_ts_next_(q);
            if (!q->w.n) return 0;
            mk_ts_next_(q);
        } else return 0;
        if ((seen & bit) || !q->w.bol) return 0;
        seen |= bit;
    }
    mk_ts_next_(q);
    return q->w.bol && h->frequencies && (d->ports != 2 || (seen & 4));
}

static inline double complex mk_ts_complex_(double x, double y)
{
    /* C11 6.2.5 gives complex the representation of a two-element real array. */
    double a[2] = {x, y};
    double complex z;
    memcpy(&z, a, sizeof z);
    return z;
}

static inline int mk_ts_pair_(mk_ts_lexer_ *q, mk_ts_format format, double complex *z)
{
    double x, y;
    if (!mk_ts_number_(q, 0, &x) || !mk_ts_number_(q, 0, &y)) return 0;
    if (format != MK_TS_RI) {
        double mag = x, rad = remainder(y, 360.0) * (3.14159265358979323846 / 180.0);
#if defined(MK_MUTATE) && MK_MUTATE == 2172
        rad = y;
#endif
        if (format == MK_TS_DB) {
            double scale = 20.0;
#if defined(MK_MUTATE) && MK_MUTATE == 2171
            scale = 10.0;
#endif
            mag = pow(10.0, x / scale);
        }
        if (!isfinite(mag) || mag < 0) return 0;
        x = mag * cos(rad);
        y = mag * sin(rad);
    }
    *z = mk_ts_complex_(x, y);
    return 1;
}

static inline int mk_ts_matrix_(mk_ts_lexer_ *q, const mk_touchstone *d, mk_ts_head_ h, double complex *out)
{
    size_t n = d->ports;
    for (size_t i = 0; i < n; ++i) {
        size_t lo = h.triangle > 0 ? i : 0;
        size_t hi = h.triangle < 0 ? i + 1 : n;
        for (size_t j = lo; j < hi; ++j) {
            double complex z;
            if (!mk_ts_pair_(q, d->format, &z)) return 0;
            int transpose = !h.triangle && n == 2 && h.transpose;
#if defined(MK_MUTATE) && MK_MUTATE == 2168
            transpose = 0;
#endif
            out[transpose ? j * n + i : i * n + j] = z;
            if (h.triangle && i != j) {
#if defined(MK_MUTATE) && MK_MUTATE == 2169
                z = conj(z);
#endif
                out[j * n + i] = z;
            }
        }
    }
    return 1;
}

static inline int mk_ts_data_(mk_ts_lexer_ *q, mk_touchstone *d, mk_ts_head_ h, size_t capacity)
{
    int v2 = d->version == MK_TS_V20;
    size_t stride = d->ports * d->ports;
    int shift = 3 * (int)d->unit;
    double last = -1.0;
    while (q->w.n && (!v2 || d->frequencies < h.frequencies)) {
        mk_ts_lexer_ start = *q;
        double hz;
        if (!q->w.bol || !mk_ts_number_(q, shift, &hz) || hz < 0) return 0;
        if (hz <= last) {
            if (v2 || d->ports != 2) return 0;
            *q = start;
            break;
        }
        size_t k = d->frequencies;
        if (k >= capacity || !mk_ts_matrix_(q, d, h, d->matrix + k * stride)) return 0;
        d->hz[k] = last = hz;
        ++d->frequencies;
    }
    if (!d->frequencies || (v2 && d->frequencies != h.frequencies)) return 0;
    if (v2 && h.noise) {
        if (!q->w.bol || !mk_ts_is_(q->w, "[Noise Data]")) return 0;
        mk_ts_next_(q);
    }
    double lastnoise = -1.0;
    while (q->w.n && (!v2 || d->noise_skipped < h.noise)) {
        double hz, ignored;
        if (!q->w.bol || !mk_ts_number_(q, shift, &hz) || hz < 0 || hz <= lastnoise ||
            (!d->noise_skipped && hz > last)) return 0;
        for (int i = 0; i < 4; ++i)
            if (q->w.bol || !mk_ts_number_(q, 0, &ignored)) return 0;
        if (!q->w.bol) return 0;
        ++d->noise_skipped;
        lastnoise = hz;
    }
    if (v2) {
        if (d->noise_skipped != h.noise) return 0;
#if !defined(MK_MUTATE) || MK_MUTATE != 2175
        if (!q->w.bol || !mk_ts_is_(q->w, "[End]")) return 0;
#endif
        mk_ts_next_(q);
    }
#if defined(MK_MUTATE) && MK_MUTATE == 2173
    d->noise_skipped = 0;
#endif
    return !q->w.n;
}

static inline int mk_ts_parse_(char *text, size_t bytes, char *number, size_t legacy_ports, mk_touchstone *d)
{
    mk_ts_lexer_ q = {text, text, number, 0, {0}};
    mk_ts_next_(&q);
    int v2 = mk_ts_is_(q.w, "[Version]");
    d->version = v2 ? MK_TS_V20 : MK_TS_V11;
    if (v2) {
        mk_ts_next_(&q);
        if (q.w.bol || !mk_ts_is_(q.w, "2.0")) return 0;
        mk_ts_next_(&q);
    }
    if (!q.w.bol || !mk_ts_is_(q.w, "#")) return 0;
    mk_ts_lexer_ options = q;
    q.ignore_option = 1;
    do { mk_ts_next_(&q); } while (!q.w.bol);
    size_t n = legacy_ports;
    if (v2) {
        if (!mk_ts_is_(q.w, "[Number of Ports]")) return 0;
        mk_ts_next_(&q);
        if (q.w.bol || !mk_ts_count_(q.w, &n)) return 0;
        mk_ts_next_(&q);
    }
    if (!n || n > bytes / n || n > SIZE_MAX / sizeof(mk_ts_mode) || n > SIZE_MAX / sizeof(double)) return 0;
    d->ports = n;
    d->reference = (double *)malloc(n * sizeof *d->reference);
    if (!d->reference || !mk_ts_options_(options, d)) return 0;
    mk_ts_head_ header = {0, 0, 0, n == 2, 0};
    size_t capacity;
    if (v2) {
        d->mode = (mk_ts_mode *)malloc(n * sizeof *d->mode);
        if (!d->mode || !mk_ts_header_(&q, d, &header)) return 0;
        if (!header.mixed) { free(d->mode); d->mode = NULL; }
        if (!mk_ts_modes_ok_(d)) return 0;
        capacity = header.frequencies;
    } else {
        size_t tokens = 0;
        mk_ts_lexer_ scan = q;
        while (scan.w.n) { ++tokens; mk_ts_next_(&scan); }
        if (n * n > (SIZE_MAX - 1) / 2) return 0;
        /* Noise rows may increase this bound; only network frequencies are returned. */
        capacity = tokens / (2 * n * n + 1);
    }
#if defined(MK_MUTATE) && MK_MUTATE == 2170
    for (size_t k = 1; k < n; ++k) d->reference[k] = d->reference[0];
#endif
    if (!capacity || capacity > bytes / (n * n) ||
        capacity > SIZE_MAX / sizeof *d->hz || capacity > SIZE_MAX / sizeof *d->matrix / (n * n)) return 0;
    d->hz = (double *)malloc(capacity * sizeof *d->hz);
    d->matrix = (double complex *)malloc(capacity * n * n * sizeof *d->matrix);
    return d->hz && d->matrix && mk_ts_data_(&q, d, header, capacity);
}

/* Read from the current position to EOF on a seekable binary stream. A 1.x
   stream has no port-count keyword; supply the count from the .sNp extension.
   2.0 takes it from the file. Initialize out to {0} or a previous read result.
   Success (0) replaces it, failure (-1) preserves it. Noise rows are counted
   and discarded. The numeric locale must use a decimal point. */
static inline int mk_touchstone_read(FILE *f, size_t legacy_ports, mk_touchstone *out)
{
    if (!f || !out) return -1;
    long first = ftell(f);
    if (first < 0 || fseek(f, 0, SEEK_END)) return -1;
    long last = ftell(f);
    if (last <= first || fseek(f, first, SEEK_SET) || (uintmax_t)(last - first) >= SIZE_MAX) return -1;
    size_t bytes = (size_t)(last - first);
    char *text = (char *)malloc(bytes + 1);
    if (!text) return -1;
    int ok = fread(text, 1, bytes, f) == bytes;
    text[bytes] = '\0';
    size_t word = 0, longest = 0;
    for (size_t i = 0; ok && i < bytes; ++i) {
        char c = text[i];
        if (!c) ok = 0;
        word = mk_ts_space_(c) ? 0 : word + 1;
        if (word > longest) longest = word;
    }
    char *number = ok && longest <= SIZE_MAX - 32 ? (char *)malloc(longest + 32) : NULL;
    mk_touchstone d = {0};
    ok = number && mk_ts_parse_(text, bytes, number, legacy_ports, &d);
    free(number);
    free(text);
    if (!ok) { mk_touchstone_free(&d); return -1; }
    mk_touchstone_free(out);
    *out = d;
    return 0;
}

static inline int mk_ts_put_hz_(FILE *f, double hz, mk_ts_unit unit)
{
    char number[64];
    if (snprintf(number, sizeof number, "%.*e", DBL_DECIMAL_DIG - 1, hz) < 0) return 0;
    char *e = strchr(number, 'e');
    if (!e) return 0;
    *e++ = '\0';
    int shift = 3 * (int)unit;
#if defined(MK_MUTATE) && MK_MUTATE == 2167
    shift = 0;
#endif
    return fprintf(f, "%se%d", number, atoi(e) - shift) >= 0;
}

/* Legacy normalized variables are V/sqrt(R), I*sqrt(R). Translate each
   matrix entry by its response and stimulus scales when changing versions.
   Split the exponent to keep finite products out of intermediate overflow. */
static inline double complex mk_ts_convert_(const mk_touchstone *d, mk_ts_version to,
                                            size_t i, size_t j, double complex z)
{
    if (d->version == to || d->parameter == 'S') return z;
#if defined(MK_MUTATE) && MK_MUTATE == 2178
    return z;
#endif
    int row = 1, col = 1;
    if (d->parameter == 'Y') row = col = -1;
    if (d->parameter == 'H' || d->parameter == 'G') {
        row = (i == 0) == (d->parameter == 'H') ? 1 : -1;
        col = (j == 0) == (d->parameter == 'H') ? 1 : -1;
    }
    if (to == MK_TS_V11) { row = -row; col = -col; }
    int er, ec;
    double r = frexp(d->reference[i], &er), c = frexp(d->reference[j], &ec);
    double m = (row > 0 ? r : 1.0 / r) * (col > 0 ? c : 1.0 / c);
    int e = row * er + col * ec;
    if (e % 2) { m *= 2.0; --e; }
    double fraction = sqrt(m);
    int ex, ey;
    double x = frexp(creal(z), &ex), y = frexp(cimag(z), &ey);
    return mk_ts_complex_(scalbn(x * fraction, ex + e / 2), scalbn(y * fraction, ey + e / 2));
}

static inline int mk_ts_put_pair_(FILE *f, double complex z, mk_ts_format fmt)
{
    double x = creal(z), y = cimag(z);
    if (!isfinite(x) || !isfinite(y)) return 0;
    if (fmt != MK_TS_RI) {
        double mag = hypot(x, y);
        if (!isfinite(mag)) return 0;
        y = atan2(y, x) * (180.0 / 3.14159265358979323846);
        x = mag;
        if (fmt == MK_TS_DB) {
            /* Finite decimal dB representing a magnitude below half the least
               positive binary64. Reading it recovers an exact zero. */
            x = mag ? 20.0 * log10(mag) : 20.0 * (DBL_MIN_10_EXP - DBL_DECIMAL_DIG - 4);
#if defined(MK_MUTATE) && MK_MUTATE == 2177
            if (mag == 0.0) x = 0.0;
#endif
        }
    }
    int digits = DBL_DECIMAL_DIG;
#if defined(MK_MUTATE) && MK_MUTATE == 2176
    digits = 8;
#endif
    return fprintf(f, " %.*g %.*g", digits, x, digits, y) >= 0;
}

/* Write full matrices, retaining mixed-mode axes. For normalized non-S data
   d->version specifies the input convention. Noise values read earlier were
   discarded, so the output contains only the network. Returns 0 on success,
   -1 for invalid/unrepresentable values or I/O failure (output may be partial).
   Stream must be writable, and the numeric locale must use a decimal point. */
static inline int mk_touchstone_write(FILE *f, const mk_touchstone *d, mk_ts_version version,
                                     mk_ts_format fmt, mk_ts_unit unit)
{
    static const char *const units[] = {"Hz", "kHz", "MHz", "GHz"};
    static const char *const fmts[] = {"RI", "MA", "DB"};
    if (!f || !d || !d->ports || !d->frequencies || !d->reference || !d->hz || !d->matrix ||
        (version != MK_TS_V11 && version != MK_TS_V20) || (d->version != MK_TS_V11 && d->version != MK_TS_V20) ||
        (unsigned)fmt > MK_TS_DB || (unsigned)unit > MK_TS_GHZ || !d->parameter || !strchr("SYZHG", d->parameter)) return -1;
    size_t n = d->ports;
    if (n > SIZE_MAX / n || d->frequencies > SIZE_MAX / sizeof *d->matrix / (n * n) ||
        ((d->parameter == 'H' || d->parameter == 'G') && n != 2) || (d->mode && version != MK_TS_V20)) return -1;
    for (size_t i = 0; i < n; ++i)
        if (!(d->reference[i] > 0) || !isfinite(d->reference[i])) return -1;
    if (!mk_ts_modes_ok_(d)) return -1;
    int v2 = version == MK_TS_V20;
    if (v2 && fputs("[Version] 2.0\n", f) == EOF) return -1;
    if (fprintf(f, "# %s %c %s R", units[unit], d->parameter, fmts[fmt]) < 0) return -1;
    for (size_t i = 0; i < (v2 ? 1 : n); ++i)
        if (fprintf(f, " %.*g", DBL_DECIMAL_DIG, d->reference[i]) < 0) return -1;
    if (fputc('\n', f) == EOF) return -1;
    if (v2) {
        if (fprintf(f, "[Number of Ports] %zu\n[Number of Frequencies] %zu\n", n, d->frequencies) < 0) return -1;
        if (n == 2 && fputs("[Two-Port Data Order] 12_21\n", f) == EOF) return -1;
        if (fputs("[Reference]", f) == EOF) return -1;
        for (size_t i = 0; i < n; ++i)
            if (fprintf(f, " %.*g", DBL_DECIMAL_DIG, d->reference[i]) < 0) return -1;
        if (d->mode) {
            if (fputs("\n[Mixed-Mode Order]", f) == EOF) return -1;
            for (size_t i = 0; i < n; ++i) {
                mk_ts_mode m = d->mode[i];
                if (fprintf(f, " %c%zu", m.kind, m.port) < 0 ||
                    (m.other && fprintf(f, ",%zu", m.other) < 0)) return -1;
            }
        }
        if (fputs("\n[Network Data]\n", f) == EOF) return -1;
    }
    for (size_t k = 0; k < d->frequencies; ++k) {
        double hz = d->hz[k];
        if (!isfinite(hz) || hz < 0 || (k && hz <= d->hz[k - 1]) || !mk_ts_put_hz_(f, hz, unit)) return -1;
        for (size_t i = 0; i < n; ++i)
            for (size_t j = 0; j < n; ++j) {
                int wrap = (i && !j && n > 2) || (!v2 && j && j % 4 == 0);
#if defined(MK_MUTATE) && MK_MUTATE == 2179
                wrap = 0;
#endif
                if (wrap && fputc('\n', f) == EOF) return -1;
                int transpose = !v2 && n == 2;
#if defined(MK_MUTATE) && MK_MUTATE == 2174
                transpose = 0;
#endif
                size_t row = transpose ? j : i, col = transpose ? i : j;
                double complex value = d->matrix[(k * n + row) * n + col];
                if (!mk_ts_put_pair_(f, mk_ts_convert_(d, version, row, col, value), fmt)) return -1;
            }
        if (fputc('\n', f) == EOF) return -1;
    }
    if (v2 && fputs("[End]\n", f) == EOF) return -1;
    return fflush(f) == 0 ? 0 : -1;
}
#endif
