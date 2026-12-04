/* Integer signals in a CAN data payload. Open one BO_ line with
   mk_can_parse_message and each SG_ line with mk_can_parse_signal, or fill
   the descriptors directly. mk_can_parse reads all message and signal lines
   from a complete NUL-terminated DBC. mk_can_bind checks the signal table once.
   Keep it unchanged while the message uses it. Parsed names, the unit and
   the receivers are views into the original, NUL-terminated lines.

   Pass the arbitration ID, extended flag and actual payload byte count.
   Decode returns the exact unsigned wire bits, the scaled physical value and
   the inclusive range status. DBC [0|0] means the range is unspecified.
   mk_can_encode rounds a physical value to the nearest raw integer, halfway
   away from zero. mk_can_encode_raw writes the exact bits, including raw
   values outside the physical range. In single-signal calls write the
   selector first. A branch matches the unscaled selector bits. The whole-
   frame calls visit all active signals and set the selector first when writing.

   Calls return MK_CAN_OK on success. A branch belonging to another selector
   value returns MK_CAN_INACTIVE. All other refusals return MK_CAN_INVALID.
   Refusals leave output bytes and objects untouched. Text numbers use the C
   numeric locale. Single-level integer multiplexing, up to 64 payload bytes
   and 1 to 64 bits per signal. No transport, floating signal types, or
   extended multiplexing. CSS Electronics, CAN Bus — The Ultimate Guide
   (January 2023), pp. 94–95 and 98. */
#ifndef MK_CAN_H
#define MK_CAN_H
#include <float.h>
#include <math.h>
#include <stddef.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>

enum { MK_CAN_INVALID = -1, MK_CAN_OK = 0, MK_CAN_INACTIVE = 1 };
enum { MK_CAN_RANGE_UNKNOWN = -1, MK_CAN_OUTSIDE = 0, MK_CAN_WITHIN = 1 };
typedef enum { MK_CAN_MOTOROLA = 0, MK_CAN_INTEL = 1 } mk_can_order;
typedef enum { MK_CAN_ALWAYS, MK_CAN_SELECTOR, MK_CAN_BRANCH } mk_can_mux;
typedef enum { MK_CAN_RAW, MK_CAN_PHYSICAL } mk_can_encoding;
typedef struct { const char *text; size_t length; } mk_can_text;
typedef struct {
    unsigned start, bits;
    mk_can_order order;
    int is_signed;
    double factor, offset, min, max;
    int range_unspecified; /* set by the reader for [0|0] */
    mk_can_mux mux;
    uint64_t branch;
    mk_can_text name, unit, receivers;
} mk_can_signal;
typedef struct {
    uint32_t id;
    int extended;
    unsigned bytes;
    mk_can_text name, sender;
    const mk_can_signal *signals;
    size_t count, selector;
} mk_can_message;
typedef struct {
    uint64_t raw; /* the exact bits, including for a signed signal */
    double physical;
    int in_range, active;
} mk_can_value;

static inline int mk_can_id_(uint32_t id, int extended)
{
    return (extended == 0 && id <= 0x7ffu) ||
           (extended == 1 && id <= 0x1fffffffu);
}

static inline uint64_t mk_can_mask_(unsigned bits)
{
    return UINT64_MAX >> (64 - bits);
}

static inline int mk_can_fits_(const mk_can_signal *s, unsigned bytes)
{
    if (bytes > 64 || s->start >= bytes * 8 || s->bits == 0 || s->bits > 64 ||
        (s->order != MK_CAN_MOTOROLA && s->order != MK_CAN_INTEL) ||
        (s->is_signed != 0 && s->is_signed != 1) ||
        (s->mux != MK_CAN_ALWAYS && s->mux != MK_CAN_SELECTOR && s->mux != MK_CAN_BRANCH) ||
        !isfinite(s->factor) || s->factor == 0.0 || !isfinite(s->offset) ||
        !isfinite(s->min) || !isfinite(s->max) || s->min > s->max ||
        (s->range_unspecified != 0 && s->range_unspecified != 1) ||
        (s->name.length && !s->name.text))
        return 0;
    unsigned first = s->order == MK_CAN_INTEL ? s->start : (s->start ^ 7u);
    return s->bits <= bytes * 8 - first;
}

/* k counts from the first bit specified in DBC text, LSB for Intel and
   MSB for Motorola. Reflecting the bit index within each byte turns the
   Motorola walk into addition across byte boundaries. */
static inline unsigned mk_can_position_(const mk_can_signal *s, unsigned k)
{
    if (s->order == MK_CAN_INTEL) return s->start + k;
#if defined(MK_MUTATE) && MK_MUTATE == 3853
    return ((s->start ^ 7u) + k) ^ 6u;
#else
    return ((s->start ^ 7u) + k) ^ 7u;
#endif
}

static inline unsigned mk_can_shift_(const mk_can_signal *s, unsigned k)
{
#if defined(MK_MUTATE) && MK_MUTATE == 3852
    return s->bits - 1 - k;
#else
    return s->order == MK_CAN_INTEL ? k : s->bits - 1 - k;
#endif
}

/* Attaches caller-owned descriptors. Mutually exclusive branches may share
   bits. A branch must be selectable and the selector must be unique. */
static inline int mk_can_bind(mk_can_message *m, const mk_can_signal *signals, size_t count)
{
    if (!m || !mk_can_id_(m->id, m->extended) || m->bytes > 64 ||
        (count && !signals) || count > SIZE_MAX / sizeof *signals)
        return MK_CAN_INVALID;
    size_t selector = SIZE_MAX;
    for (size_t i = 0; i < count; ++i) {
        const mk_can_signal *s = &signals[i];
        if (!mk_can_fits_(s, m->bytes)) return MK_CAN_INVALID;
        if (s->mux == MK_CAN_SELECTOR) {
            if (selector != SIZE_MAX) return MK_CAN_INVALID;
            selector = i;
        }
        uint8_t occupied[64] = {0};
        for (unsigned k = 0; k < s->bits; ++k) {
            unsigned p = mk_can_position_(s, k);
            occupied[p / 8] |= (uint8_t)(1u << (p % 8));
        }
        for (size_t j = 0; j < i; ++j) {
            const mk_can_signal *other = &signals[j];
            if (s->name.length && s->name.length == other->name.length &&
                memcmp(s->name.text, other->name.text, s->name.length) == 0) return MK_CAN_INVALID;
            if (s->mux == MK_CAN_BRANCH && other->mux == MK_CAN_BRANCH &&
                s->branch != other->branch) continue;
            for (unsigned k = 0; k < other->bits; ++k) {
                unsigned p = mk_can_position_(other, k);
#if defined(MK_MUTATE) && MK_MUTATE == 3859
                (void)occupied[p / 8];
#else
                if (occupied[p / 8] & (1u << (p % 8))) return MK_CAN_INVALID;
#endif
            }
        }
    }
    for (size_t i = 0; i < count; ++i)
        if (signals[i].mux == MK_CAN_BRANCH &&
            (selector == SIZE_MAX || signals[i].branch > mk_can_mask_(signals[selector].bits)))
            return MK_CAN_INVALID;
    m->signals = signals;
    m->count = count;
    m->selector = selector;
    return MK_CAN_OK;
}

static inline uint64_t mk_can_get_(const mk_can_signal *s, const uint8_t *data)
{
    uint64_t raw = 0;
    for (unsigned k = 0; k < s->bits; ++k) {
        unsigned p = mk_can_position_(s, k);
        unsigned bit = (data[p / 8] >> (p % 8)) & 1u;
        raw |= (uint64_t)bit << mk_can_shift_(s, k);
    }
    return raw;
}

static inline void mk_can_set_(const mk_can_signal *s, uint8_t *data, uint64_t raw)
{
    for (unsigned k = 0; k < s->bits; ++k) {
        unsigned p = mk_can_position_(s, k);
        unsigned mask = 1u << (p % 8);
        unsigned bit = (unsigned)((raw >> mk_can_shift_(s, k)) & 1u);
        data[p / 8] = (uint8_t)((data[p / 8] & ~mask) | (bit << (p % 8)));
    }
}

static inline int mk_can_frame_(const mk_can_message *m, uint32_t id, int extended,
                                const uint8_t *data, size_t bytes)
{
    return m && id == m->id && extended == m->extended && mk_can_id_(id, extended) &&
           bytes == m->bytes && bytes <= 64 && (bytes == 0 || data) &&
           (m->count == 0 || m->signals) && (m->selector == SIZE_MAX || m->selector < m->count);
}

static inline int mk_can_active_(const mk_can_signal *s, uint64_t selected)
{
#if defined(MK_MUTATE) && MK_MUTATE == 3856
    (void)s;
    (void)selected;
    return 1;
#else
    return s->mux != MK_CAN_BRANCH || selected == s->branch;
#endif
}

static inline int mk_can_access_(const mk_can_message *m, uint32_t id, int extended,
                                 const uint8_t *data, size_t bytes, size_t index)
{
    if (!mk_can_frame_(m, id, extended, data, bytes) || index >= m->count) return MK_CAN_INVALID;
    const mk_can_signal *s = &m->signals[index];
    if (s->mux == MK_CAN_BRANCH) {
        if (m->selector == SIZE_MAX) return MK_CAN_INVALID;
        if (!mk_can_active_(s, mk_can_get_(&m->signals[m->selector], data))) return MK_CAN_INACTIVE;
    }
    return MK_CAN_OK;
}

static inline double mk_can_physical_(const mk_can_signal *s, uint64_t raw)
{
    long double value = (long double)raw;
#if !defined(MK_MUTATE) || MK_MUTATE != 3854
    if (s->is_signed && (raw >> (s->bits - 1)))
        value = -(long double)((~raw & mk_can_mask_(s->bits)) + UINT64_C(1));
#endif
    value = fmal(value, (long double)s->factor, (long double)s->offset);
    if (value > (long double)DBL_MAX) return HUGE_VAL;
    if (value < -(long double)DBL_MAX) return -HUGE_VAL;
    return (double)value;
}

static inline int mk_can_range_(const mk_can_signal *s, double v)
{
    if (s->range_unspecified) return MK_CAN_RANGE_UNKNOWN;
    return v >= s->min && v <= s->max ? MK_CAN_WITHIN : MK_CAN_OUTSIDE;
}

static inline mk_can_value mk_can_value_(const mk_can_signal *s, const uint8_t *data)
{
    uint64_t raw = mk_can_get_(s, data);
    double v = mk_can_physical_(s, raw);
    return (mk_can_value){raw, v, mk_can_range_(s, v), 1};
}

static inline int mk_can_decode(const mk_can_message *m, uint32_t id, int extended,
                                const uint8_t *data, size_t bytes, size_t index, mk_can_value *out)
{
    if (!out) return MK_CAN_INVALID;
    int status = mk_can_access_(m, id, extended, data, bytes, index);
    if (status != MK_CAN_OK) return status;
    *out = mk_can_value_(&m->signals[index], data);
    return MK_CAN_OK;
}

static inline int mk_can_encode_raw(const mk_can_message *m, uint32_t id, int extended,
                                    uint8_t *data, size_t bytes, size_t index, uint64_t raw)
{
    int status = mk_can_access_(m, id, extended, data, bytes, index);
    if (status != MK_CAN_OK) return status;
    const mk_can_signal *s = &m->signals[index];
    if (raw > mk_can_mask_(s->bits)) return MK_CAN_INVALID;
    mk_can_set_(s, data, raw);
    return MK_CAN_OK;
}

static inline int mk_can_encode(const mk_can_message *m, uint32_t id, int extended,
                                uint8_t *data, size_t bytes, size_t index, double physical)
{
    int status = mk_can_access_(m, id, extended, data, bytes, index);
    if (status != MK_CAN_OK) return status;
    const mk_can_signal *s = &m->signals[index];
    if (!isfinite(physical) || mk_can_range_(s, physical) == MK_CAN_OUTSIDE) return MK_CAN_INVALID;
    long double delta = (long double)physical - (long double)s->offset;
    long double f = (long double)s->factor;
    long double q = isfinite(delta) ? delta / f : (long double)physical / f - (long double)s->offset / f;
#if defined(MK_MUTATE) && MK_MUTATE == 3855
    q = truncl(q);
#else
    q = roundl(q);
#endif
    long double limit = ldexpl(1.0L, (int)s->bits - s->is_signed);
    if (!isfinite(q) || q >= limit || q < (s->is_signed ? -limit : 0.0L)) return MK_CAN_INVALID;
    uint64_t raw = (uint64_t)fabsl(q);
    if (q < 0.0L) raw = (UINT64_C(0) - raw) & mk_can_mask_(s->bits);
    double represented = mk_can_physical_(s, raw);
    if (!isfinite(represented) || mk_can_range_(s, represented) == MK_CAN_OUTSIDE) return MK_CAN_INVALID;
    mk_can_set_(s, data, raw);
    return MK_CAN_OK;
}

/* Provide at least m->count output values, disjoint from the bound table
   and the input bytes. Entries follow descriptor order. Inactive entries
   have active=0 and zero value fields. */
static inline int mk_can_decode_frame(const mk_can_message *m, uint32_t id, int extended,
                                      const uint8_t *data, size_t bytes,
                                      mk_can_value *values, size_t capacity)
{
    if (!mk_can_frame_(m, id, extended, data, bytes) || capacity < m->count ||
        (m->count && !values)) return MK_CAN_INVALID;
    uint64_t selected = m->selector == SIZE_MAX ? 0 : mk_can_get_(&m->signals[m->selector], data);
    for (size_t i = 0; i < m->count; ++i) {
        const mk_can_signal *s = &m->signals[i];
        values[i] = mk_can_active_(s, selected) ? mk_can_value_(s, data) : (mk_can_value){0};
    }
    return MK_CAN_OK;
}

/* Only values in the selected branch or common to all branches are read.
   RAW uses their raw field, PHYSICAL their physical field. A write keeps
   all unassigned bits and commits only after the last active value fits. */
static inline int mk_can_encode_frame(const mk_can_message *m, uint32_t id, int extended,
                                      uint8_t *data, size_t bytes, const mk_can_value *values,
                                      size_t count, mk_can_encoding encoding)
{
    if (!mk_can_frame_(m, id, extended, data, bytes) || count < m->count || (m->count && !values) ||
        (encoding != MK_CAN_RAW && encoding != MK_CAN_PHYSICAL)) return MK_CAN_INVALID;
    uint8_t staged[64];
    if (bytes) memcpy(staged, data, bytes);
    uint64_t selected = 0;
    /* Visit the selector first independently of its position in the DBC. */
    for (size_t step = 0; step < m->count; ++step) {
        size_t i = step;
        if (m->selector != SIZE_MAX && step <= m->selector) i = step == 0 ? m->selector : step - 1;
        if (!mk_can_active_(&m->signals[i], selected)) continue;
        int status = encoding == MK_CAN_RAW
            ? mk_can_encode_raw(m, id, extended, staged, bytes, i, values[i].raw)
            : mk_can_encode(m, id, extended, staged, bytes, i, values[i].physical);
        if (status != MK_CAN_OK) return MK_CAN_INVALID;
        if (i == m->selector) selected = mk_can_get_(&m->signals[i], staged);
    }
    if (bytes) memcpy(data, staged, bytes);
    return MK_CAN_OK;
}

static inline const char *mk_can_space_(const char *p)
{
    while (*p == ' ' || *p == '\t') ++p;
    return p;
}

static inline int mk_can_end_(const char *p)
{
    p = mk_can_space_(p);
    if (*p == '\r') ++p;
    if (*p == '\n') ++p;
    return *p == '\0';
}

static inline int mk_can_digit_(char c) { return c >= '0' && c <= '9'; }

static inline int mk_can_letter_(char c)
{
    return (c >= 'a' && c <= 'z') || (c >= 'A' && c <= 'Z') || c == '_';
}

static inline int mk_can_ident_(const char **p, mk_can_text *out)
{
    const char *start = mk_can_space_(*p), *end = start;
    if (!mk_can_letter_(*end)) return 0;
    do ++end; while (mk_can_letter_(*end) || mk_can_digit_(*end));
    *out = (mk_can_text){start, (size_t)(end - start)};
    *p = end;
    return 1;
}

static inline int mk_can_key_(const char **p, const char *key)
{
    mk_can_text name;
    return mk_can_ident_(p, &name) && name.length == strlen(key) &&
           memcmp(name.text, key, name.length) == 0 && (**p == ' ' || **p == '\t');
}

static inline int mk_can_char_(const char **p, char c)
{
    const char *start = mk_can_space_(*p);
    if (*start != c) return 0;
    *p = start + 1;
    return 1;
}

static inline int mk_can_uint_(const char **p, uint64_t *out)
{
    const char *q = mk_can_space_(*p);
    if (!mk_can_digit_(*q)) return 0;
    uint64_t n = 0;
    do {
        unsigned digit = (unsigned)(*q++ - '0');
        if (n > (UINT64_MAX - digit) / 10) return 0;
        n = n * 10 + digit;
    } while (mk_can_digit_(*q));
    *out = n;
    *p = q;
    return 1;
}

static inline int mk_can_number_(const char **p, double *out)
{
    const char *start = mk_can_space_(*p), *q = start;
    if (*q == '+' || *q == '-') ++q;
    const char *digits = q;
    while (mk_can_digit_(*q)) ++q;
    int any = q != digits;
    if (*q == '.') {
        digits = ++q;
        while (mk_can_digit_(*q)) ++q;
        any |= q != digits;
    }
    if (!any) return 0;
    if (*q == 'e' || *q == 'E') {
        ++q;
        if (*q == '+' || *q == '-') ++q;
        if (!mk_can_digit_(*q)) return 0;
        while (mk_can_digit_(*q)) ++q;
    }
    char *end;
    double v = strtod(start, &end);
    if (end != q || !isfinite(v)) return 0;
    *p = q;
    *out = v;
    return 1;
}

static inline int mk_can_parse_message(const char *line, mk_can_message *out)
{
    mk_can_message m = {0};
    uint64_t id, bytes;
    if (!line || !out || !mk_can_key_(&line, "BO_") || !mk_can_uint_(&line, &id) ||
        (*line != ' ' && *line != '\t') || !mk_can_ident_(&line, &m.name) ||
        !mk_can_char_(&line, ':') || !mk_can_uint_(&line, &bytes) ||
        (*line != ' ' && *line != '\t') || !mk_can_ident_(&line, &m.sender) ||
        !mk_can_end_(line) || id > UINT32_MAX || bytes > 64) return MK_CAN_INVALID;
    m.extended = (int)(id >> 31);
    m.id = (uint32_t)id & UINT32_C(0x7fffffff);
    if (!mk_can_id_(m.id, m.extended)) return MK_CAN_INVALID;
#if defined(MK_MUTATE) && MK_MUTATE == 3858
    m.extended = 0;
#endif
    m.bytes = (unsigned)bytes;
    m.selector = SIZE_MAX;
    *out = m;
    return MK_CAN_OK;
}

static inline int mk_can_parse_signal(const char *line, mk_can_signal *out)
{
    mk_can_signal s = {0};
    uint64_t start, bits;
    if (!line || !out || !mk_can_key_(&line, "SG_") || !mk_can_ident_(&line, &s.name))
        return MK_CAN_INVALID;
    line = mk_can_space_(line);
    if (*line == 'M') {
        s.mux = MK_CAN_SELECTOR;
        ++line;
    } else if (*line == 'm') {
        ++line;
        if (!mk_can_digit_(*line) || !mk_can_uint_(&line, &s.branch)) return MK_CAN_INVALID;
        s.mux = MK_CAN_BRANCH;
    }
    if (!mk_can_char_(&line, ':') || !mk_can_uint_(&line, &start) ||
        !mk_can_char_(&line, '|') || !mk_can_uint_(&line, &bits) ||
        !mk_can_char_(&line, '@')) return MK_CAN_INVALID;
    line = mk_can_space_(line);
    if (*line != '1' && *line != '0') return MK_CAN_INVALID;
    s.order = *line++ == '1' ? MK_CAN_INTEL : MK_CAN_MOTOROLA;
#if defined(MK_MUTATE) && MK_MUTATE == 3857
    s.order = s.order == MK_CAN_MOTOROLA ? MK_CAN_INTEL : MK_CAN_MOTOROLA;
#endif
    if (*line != '+' && *line != '-') return MK_CAN_INVALID;
    s.is_signed = *line++ == '-';
    if (!mk_can_char_(&line, '(') || !mk_can_number_(&line, &s.factor) ||
        !mk_can_char_(&line, ',') || !mk_can_number_(&line, &s.offset) ||
        !mk_can_char_(&line, ')') || !mk_can_char_(&line, '[') ||
        !mk_can_number_(&line, &s.min) || !mk_can_char_(&line, '|') ||
        !mk_can_number_(&line, &s.max) || !mk_can_char_(&line, ']') ||
        !mk_can_char_(&line, '"')) return MK_CAN_INVALID;
    s.unit.text = line;
    while (*line && *line != '"' && *line != '\r' && *line != '\n') ++line;
    if (*line != '"') return MK_CAN_INVALID;
    s.unit.length = (size_t)(line - s.unit.text);
    line = mk_can_space_(line + 1);
    s.receivers.text = line;
    mk_can_text receiver;
    do {
        if (!mk_can_ident_(&line, &receiver)) return MK_CAN_INVALID;
        s.receivers.length = (size_t)(line - s.receivers.text);
    } while (mk_can_char_(&line, ','));
    if (!mk_can_end_(line) || start >= 512 || bits == 0 || bits > 64) return MK_CAN_INVALID;
    s.start = (unsigned)start;
    s.bits = (unsigned)bits;
    s.range_unspecified = s.min == 0.0 && s.max == 0.0;
    if (!mk_can_fits_(&s, 64)) return MK_CAN_INVALID;
    *out = s;
    return MK_CAN_OK;
}

typedef struct {
    mk_can_message *messages;
    mk_can_signal *signals;
    size_t count, signal_count;
    char *text;
} mk_can_db;

static inline void mk_can_free(mk_can_db *d)
{
    if (d) {
        free(d->messages);
        free(d->signals);
        free(d->text);
        *d = (mk_can_db){0};
    }
}

static inline const mk_can_message *mk_can_find(const mk_can_db *d, uint32_t id, int extended)
{
    if (d)
        for (size_t i = 0; i < d->count; ++i)
            if (d->messages[i].id == id && d->messages[i].extended == extended)
                return &d->messages[i];
    return NULL;
}

static inline int mk_can_is_(mk_can_text token, const char *text)
{
    return token.length == strlen(text) && memcmp(token.text, text, token.length) == 0;
}

static inline void *mk_can_grow_(void *data, size_t *capacity, size_t item)
{
    if (*capacity > SIZE_MAX / 2) return NULL;
    size_t n = *capacity ? *capacity * 2 : 8;
    if (n > SIZE_MAX / item) return NULL;
    void *grown = realloc(data, n * item);
    if (grown) *capacity = n;
    return grown;
}

/* Names in sections such as NS_ are bare keywords. Other metadata can contain
   quoted multiline comments with text that looks like a message definition. */
static inline int mk_can_quotes_(const char *line, int quoted)
{
    while (*line) {
        if (*line == '"') quoted = !quoted;
        else if (quoted && *line == '\\' && line[1]) ++line;
        ++line;
    }
    return quoted;
}

/* Initialize *out to {0}, or pass a database previously returned here.
   On success the new database owns its text, names and arrays until free.
   Keeps BO_/SG_ lines in input order. Other records are metadata except
   those declaring different wire types or extended multiplexer rules,
   which the reader refuses. The pseudo message 3221225472
   (VECTOR__INDEPENDENT_SIG_MSG), where DBC editors keep signals that belong
   to no message, is skipped with its SG_ lines. */
static inline int mk_can_parse(const char *text, mk_can_db *out)
{
    if (!text || !out) return MK_CAN_INVALID;
    mk_can_db d = {0};
    size_t length = strlen(text), message_capacity = 0, signal_capacity = 0;
    d.text = (char *)malloc(length + 1);
    if (!d.text) return MK_CAN_INVALID;
    memcpy(d.text, text, length + 1);
    int quoted = 0, unassigned = 0;
    for (char *line = d.text, *next; line; line = next) {
        next = strchr(line, '\n');
        if (next) *next++ = '\0';
        const char *p = line;
        mk_can_text keyword;
        if (quoted || !mk_can_ident_(&p, &keyword)) {
            quoted = mk_can_quotes_(line, quoted);
        } else if (mk_can_is_(keyword, "BO_")) {
            const char *q = p;
            uint64_t raw_id;
            unassigned = mk_can_uint_(&q, &raw_id) && raw_id == UINT64_C(3221225472);
            if (unassigned) continue;
            mk_can_message m;
            if (mk_can_parse_message(line, &m) || mk_can_find(&d, m.id, m.extended)) goto invalid;
            for (size_t i = 0; i < d.count; ++i) {
                mk_can_text name = d.messages[i].name;
                if (m.name.length == name.length && memcmp(m.name.text, name.text, name.length) == 0)
                    goto invalid;
            }
            if (d.count == message_capacity) {
                mk_can_message *v = (mk_can_message *)mk_can_grow_(d.messages, &message_capacity, sizeof *v);
                if (!v) goto invalid;
                d.messages = v;
            }
            d.messages[d.count++] = m;
        } else if (mk_can_is_(keyword, "SG_")) {
            if (unassigned) continue;
            mk_can_signal s;
            if (d.count == 0 || mk_can_parse_signal(line, &s)) goto invalid;
            if (d.signal_count == signal_capacity) {
                mk_can_signal *v = (mk_can_signal *)mk_can_grow_(d.signals, &signal_capacity, sizeof *v);
                if (!v) goto invalid;
                d.signals = v;
            }
            d.signals[d.signal_count++] = s;
            ++d.messages[d.count - 1].count;
        } else if (mk_can_is_(keyword, "SG_MUL_VAL_") && !mk_can_end_(p)) {
            goto invalid;
        } else if (mk_can_is_(keyword, "SIG_VALTYPE_") && !mk_can_end_(p)) {
            uint64_t id, type;
            mk_can_text name;
            if (!mk_can_uint_(&p, &id) || !mk_can_ident_(&p, &name) ||
                !mk_can_char_(&p, ':') || !mk_can_uint_(&p, &type) || type != 0 ||
                !mk_can_char_(&p, ';') || !mk_can_end_(p)) goto invalid;
        } else {
            quoted = mk_can_quotes_(line, quoted);
        }
    }
    if (quoted || d.count == 0) goto invalid;
    size_t offset = 0;
    for (size_t i = 0; i < d.count; ++i) {
        mk_can_message *m = &d.messages[i];
        const mk_can_signal *signals = m->count ? d.signals + offset : NULL;
        if (mk_can_bind(m, signals, m->count)) goto invalid;
        offset += m->count;
    }
    mk_can_free(out);
    *out = d;
    return MK_CAN_OK;
invalid:
    mk_can_free(&d);
    return MK_CAN_INVALID;
}
#endif
