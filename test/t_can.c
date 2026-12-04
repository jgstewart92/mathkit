/* The layout oracle walks physical wire positions one bit at a time. It
   also constructs each expected byte separately from the codec, leaving
   unrelated bits set to their original pattern. All messages are synthetic. */
#include "../include/mk_can.h"
#include "t.h"

static mk_can_signal field(unsigned start, unsigned bits, mk_can_order order)
{
    return (mk_can_signal){.start=start, .bits=bits, .order=order, .factor=1.0,
                           .min=-DBL_MAX, .max=DBL_MAX};
}

static int text_is(mk_can_text a, const char *b)
{
    return a.length == strlen(b) && memcmp(a.text, b, a.length) == 0;
}

static uint64_t low_mask(unsigned n)
{
    return n == 64 ? UINT64_MAX : (UINT64_C(1) << n) - 1;
}

static unsigned advance(unsigned p, mk_can_order order)
{
    if (order == MK_CAN_INTEL) return p + 1;
    return (p % 8) ? p - 1 : p + 15;
}

static int layouts(mk_can_order order)
{
    uint8_t original[64], actual[64], expected[64];
    for (unsigned j = 0; j < 64; ++j) original[j] = (uint8_t)(0x3d + 109 * j);
    mk_can_message m = {.id=291, .bytes=64};
    for (unsigned start = 0; start < 512; ++start) {
        for (unsigned n = 1; n <= 64; ++n) {
            uint64_t pattern = (UINT64_C(0x8d1932a46cd1aff0) ^ (29u * start + n)) & low_mask(n);
            uint64_t read = 0;
            unsigned p = start, k = 0;
            memcpy(expected, original, 64);
            for (; k < n && p < 512; ++k, p = advance(p, order)) {
                unsigned shift = order == MK_CAN_INTEL ? k : n - 1 - k;
                uint8_t mask = (uint8_t)(1u << (p % 8));
                if (original[p / 8] & mask) read |= UINT64_C(1) << shift;
                if ((pattern >> shift) & 1u) expected[p / 8] |= mask;
                else expected[p / 8] &= (uint8_t)~mask;
            }
            mk_can_signal s = field(start, n, order);
            int status = mk_can_bind(&m, &s, 1);
            if (k != n) {
                if (status != MK_CAN_INVALID) return 0;
                continue;
            }
            memcpy(actual, original, 64);
            mk_can_value sample;
            if (status != MK_CAN_OK || mk_can_decode(&m, 291, 0, actual, 64, 0, &sample) ||
                sample.raw != read || mk_can_encode_raw(&m, 291, 0, actual, 64, 0, pattern) ||
                memcmp(expected, actual, 64) || mk_can_decode(&m, 291, 0, actual, 64, 0, &sample) ||
                sample.raw != pattern) return 0;
        }
    }
    return 1;
}

static int signed_scaling(void)
{
    mk_can_message m = {.id=3, .bytes=8};
    mk_can_value v;
    uint8_t data[8] = {0};
    for (unsigned n = 1; n <= 64; ++n) {
        mk_can_signal s = field(7, n, MK_CAN_MOTOROLA);
        s.is_signed = 1;
        s.factor = 0.5;
        s.offset = -2.0;
        if (mk_can_bind(&m, &s, 1)) return 0;
        uint64_t sign = UINT64_C(1) << (n - 1), mask = low_mask(n);
        uint64_t check[] = {0, sign-1, sign, mask};
        long double expect[] = {0.0L, (long double)(sign-1), -(long double)sign, -1.0L};
        for (unsigned j = 0; j < 4; ++j) {
            if (mk_can_encode_raw(&m, 3, 0, data, 8, 0, check[j]) ||
                mk_can_decode(&m, 3, 0, data, 8, 0, &v) || v.raw != check[j] ||
                !v.in_range || v.physical != (double)(0.5L * expect[j] - 2.0L)) return 0;
        }
    }
    mk_can_signal s = field(0, 64, MK_CAN_INTEL);
    if (mk_can_bind(&m, &s, 1) || mk_can_encode_raw(&m, 3, 0, data, 8, 0, UINT64_MAX) ||
        mk_can_decode(&m, 3, 0, data, 8, 0, &v) || v.raw != UINT64_MAX || v.physical != 0x1p64)
        return 0;
    uint8_t saved[8];
    memcpy(saved, data, 8);
    if (mk_can_encode(&m, 3, 0, data, 8, 0, 0x1p64) != MK_CAN_INVALID || memcmp(data, saved, 8))
        return 0;
    s.is_signed = 1;
    if (mk_can_bind(&m, &s, 1) || mk_can_encode(&m, 3, 0, data, 8, 0, -0x1p63) ||
        mk_can_decode(&m, 3, 0, data, 8, 0, &v) ||
        v.raw != (UINT64_C(1) << 63) || v.physical != -0x1p63) return 0;
    return 1;
}

static int ranges(void)
{
    mk_can_message m = {.id=17, .bytes=1};
    mk_can_signal s = field(0, 8, MK_CAN_INTEL);
    s.is_signed = 1;
    s.factor = -2.0;
    s.offset = 10.0;
    s.min = -30.0;
    s.max = 50.0;
    mk_can_value v;
    uint8_t data = 0xa7;
    if (mk_can_bind(&m, &s, 1) || mk_can_encode(&m, 17, 0, &data, 1, 0, 13.0) ||
        data != 0xfe || mk_can_decode(&m, 17, 0, &data, 1, 0, &v) ||
        v.physical != 14 || !v.in_range || mk_can_encode(&m, 17, 0, &data, 1, 0, 7) ||
        data != 2 || mk_can_encode(&m, 17, 0, &data, 1, 0, 50) || data != 0xec) return 0;
    const double bad[] = {51, -31, NAN, HUGE_VAL, -HUGE_VAL};
    for (size_t j = 0; j < sizeof bad / sizeof *bad; ++j)
        if (mk_can_encode(&m, 17, 0, &data, 1, 0, bad[j]) != MK_CAN_INVALID || data != 0xec) return 0;
    if (mk_can_encode_raw(&m, 17, 0, &data, 1, 0, 127) || data != 127 ||
        mk_can_decode(&m, 17, 0, &data, 1, 0, &v) || v.in_range || v.physical != -244 ||
        mk_can_encode_raw(&m, 17, 0, &data, 1, 0, 256) != MK_CAN_INVALID || data != 127) return 0;
    s.min = -3;
    if (mk_can_bind(&m, &s, 1) ||
        mk_can_encode(&m, 17, 0, &data, 1, 0, -3) != MK_CAN_INVALID || data != 127) return 0;
    if (mk_can_parse_signal("SG_ X : 0|8@1+ (1,0)[0|0]\"\" N", &s) ||
        !s.range_unspecified || mk_can_bind(&m, &s, 1) ||
        mk_can_encode(&m, 17, 0, &data, 1, 0, 91) ||
        mk_can_decode(&m, 17, 0, &data, 1, 0, &v) || v.physical != 91 ||
        v.in_range != MK_CAN_RANGE_UNKNOWN) return 0;
    s.range_unspecified = 0;
    if (mk_can_bind(&m, &s, 1) || mk_can_decode(&m, 17, 0, &data, 1, 0, &v) ||
        v.in_range != MK_CAN_OUTSIDE ||
        mk_can_encode(&m, 17, 0, &data, 1, 0, 91) != MK_CAN_INVALID || data != 91 ||
        mk_can_encode(&m, 17, 0, &data, 1, 0, 0) ||
        mk_can_decode(&m, 17, 0, &data, 1, 0, &v) || v.in_range != MK_CAN_WITHIN) return 0;
    s = field(0, 8, MK_CAN_INTEL);
    s.factor = DBL_MAX;
    s.offset = -DBL_MAX;
    return mk_can_bind(&m, &s, 1) == 0 && mk_can_encode(&m, 17, 0, &data, 1, 0, DBL_MAX) == 0 &&
           data == 2 && mk_can_decode(&m, 17, 0, &data, 1, 0, &v) == 0 &&
           v.physical == DBL_MAX && mk_can_encode_raw(&m, 17, 0, &data, 1, 0, 3) == 0 &&
           mk_can_decode(&m, 17, 0, &data, 1, 0, &v) == 0 && isinf(v.physical) && !v.in_range;
}

static int multiplex(void)
{
    mk_can_message m = {.id=0x19, .extended=1, .bytes=4};
    mk_can_signal signals[] = {field(15, 12, MK_CAN_MOTOROLA), field(8, 16, MK_CAN_INTEL),
                               field(0, 3, MK_CAN_INTEL), field(24, 8, MK_CAN_INTEL)};
    signals[0].mux = signals[1].mux = MK_CAN_BRANCH;
    signals[0].branch = 2;
    signals[1].branch = 3;
    signals[2].mux = MK_CAN_SELECTOR;
    signals[2].factor = 2;
    signals[2].offset = 50;
    uint8_t frame[] = {0xfa,0x12,0x34,0x7e};
    mk_can_value v;
    if (mk_can_bind(&m, signals, 4) || mk_can_decode(&m, 0x19, 1, frame, 4, 0, &v) ||
        v.raw != 0x123 || mk_can_decode(&m, 0x19, 1, frame, 4, 2, &v) || v.physical != 54 ||
        mk_can_decode(&m, 0x19, 1, frame, 4, 3, &v) || v.raw != 0x7e) return 0;
    mk_can_value saved;
    memcpy(&saved, &v, sizeof v);
    const uint8_t original[] = {0xfa,0x12,0x34,0x7e};
    if (mk_can_decode(&m, 0x19, 1, frame, 4, 1, &v) != MK_CAN_INACTIVE ||
        memcmp(&saved, &v, sizeof v) ||
        mk_can_encode(&m, 0x19, 1, frame, 4, 1, 33) != MK_CAN_INACTIVE ||
        mk_can_encode_raw(&m, 0x19, 1, frame, 4, 1, 33) != MK_CAN_INACTIVE ||
        memcmp(frame, original, 4)) return 0;
    const uint8_t changed[] = {0xfb,0x0d,0xbc,0x7e};
    if (mk_can_encode(&m, 0x19, 1, frame, 4, 2, 56) ||
        mk_can_encode_raw(&m, 0x19, 1, frame, 4, 1, 0xbc0d) || memcmp(frame, changed, 4) ||
        mk_can_decode(&m, 0x19, 1, frame, 4, 1, &v) || v.raw != 0xbc0d ||
        mk_can_decode(&m, 0x19, 1, frame, 4, 0, &v) != MK_CAN_INACTIVE) return 0;
    mk_can_value all[4];
    if (mk_can_decode_frame(&m, 0x19, 1, frame, 4, all, 4) || all[0].active || all[0].raw ||
        !all[1].active || all[1].raw != 0xbc0d || !all[2].active || all[2].physical != 56 ||
        !all[3].active || all[3].raw != 0x7e) return 0;
    memcpy(frame, original, 4);
    if (mk_can_encode_frame(&m, 0x19, 1, frame, 4, all, 4, MK_CAN_RAW) ||
        memcmp(frame, changed, 4)) return 0;
    all[1].physical = NAN; /* ignored by branch 2 */
    all[0].physical = 0x123;
    all[2].physical = 54;
    frame[2] = 0xd4;
    if (mk_can_encode_frame(&m, 0x19, 1, frame, 4, all, 4, MK_CAN_PHYSICAL) ||
        memcmp(frame, original, 4) || mk_can_encode_raw(&m, 0x19, 1, frame, 4, 2, 7) ||
        mk_can_decode_frame(&m, 0x19, 1, frame, 4, all, 4)) return 0;
    return !all[0].active && !all[1].active && all[2].active && all[3].active && all[3].raw == 0x7e;
}

static int signal_lines(void)
{
    const char *line = "\tSG_ Angle_2 m13 : 12|9@0- (-2.5e-1,+1E2) [-0.5|150] \"deg / s\" A, B_RX\r\n";
    mk_can_signal s;
    if (mk_can_parse_signal(line, &s) || !text_is(s.name, "Angle_2") || s.start != 12 ||
        s.bits != 9 || s.order != MK_CAN_MOTOROLA || !s.is_signed || s.factor != -0.25 ||
        s.offset != 100 || s.min != -0.5 || s.max != 150 || s.mux != MK_CAN_BRANCH ||
        s.branch != 13 || !text_is(s.unit, "deg / s") || !text_is(s.receivers, "A, B_RX")) return 0;
    if (mk_can_parse_signal("SG_ C M : 0|8@1+ (1,0)[0|255]\"\" N", &s) ||
        s.mux != MK_CAN_SELECTOR || s.is_signed || s.order != MK_CAN_INTEL) return 0;
    const char *bad[] = {
        "SG_ s : 0|65@1+ (1,0)[0|3]\"\" N", "SG_ s : 0|0@1+ (1,0)[0|3]\"\" N",
        "SG_ s m1M : 0|8@1+ (1,0)[0|3]\"\" N", "SG_ s : 0|8@2+ (1,0)[0|3]\"\" N",
        "SG_ s : 0|8@1+ (0,0)[0|3]\"\" N", "SG_ s : 0|8@1+ (nan,0)[0|3]\"\" N",
        "SG_ s : 0|8@1+ (1,0)[3|0]\"\" N", "SG_ s : 0|8@1+ (1,0)[0|3]\"\" N,",
        "SG_ s : 0|8@1+ (1,0)[0|3]\"bad N", "SG_ s : 0|8@1+ (1e,0)[0|3]\"\" N",
        "SG_ s : 0|8@1+ (1,0)[0|3]\"\" N junk", "SG_ s : 511|2@1+ (1,0)[0|3]\"\" N",
        "SG_ s m18446744073709551616: 0|8@1+ (1,0)[0|3]\"\" N"
    };
    mk_can_signal saved;
    memcpy(&saved, &s, sizeof s);
    for (size_t j = 0; j < sizeof bad / sizeof *bad; ++j)
        if (mk_can_parse_signal(bad[j], &s) != MK_CAN_INVALID || memcmp(&saved, &s, sizeof s)) return 0;
    const char *db_text = "BO_ 6 Sensor: 2 Source\n"
        "SG_ A m1 : 7|8@0+ (1,0)[0|255]\"\" R\n"
        "SG_ B m0 : 0|8@1- (2,0)[-256|254]\"\" R\n"
        "SG_ Which M : 8|1@1+ (1,0)[0|1]\"\" R";
    mk_can_db db = {0};
    if (mk_can_parse(db_text, &db)) return 0;
    mk_can_value values[3];
    uint8_t data[] = {0x80,0x42};
    int ok = !mk_can_decode_frame(&db.messages[0], 6, 0, data, 2, values, 3) &&
             !values[0].active && values[1].active && values[1].physical == -256 &&
             values[2].active && values[2].raw == 0;
    if (ok) {
        values[0].physical = 37;
        values[2].physical = 1;
        ok = !mk_can_encode_frame(&db.messages[0], 6, 0, data, 2, values, 3, MK_CAN_PHYSICAL) &&
             data[0] == 37 && data[1] == 0x43;
    }
    mk_can_free(&db);
    return ok;
}

static int message_lines(void)
{
    mk_can_message m;
    if (mk_can_parse_message("BO_ 536: 1 Node", &m) != MK_CAN_INVALID ||
        mk_can_parse_message("BO_ 2684354559 Ext: 64 Vector__XXX", &m) ||
        m.id != 0x1fffffff || m.extended != 1 || m.bytes != 64 ||
        !text_is(m.name, "Ext") || !text_is(m.sender, "Vector__XXX") || m.count != 0) return 0;
    const char *bad[] = {"BO_ 3200 Bad: 8 W", "BO_ 4294967296 Bad: 8 W",
        "BO_ 2684354560 Bad: 8 W", "BO_ 42 Bad: 65 W", "BO_ 42 Bad: 3 W extra",
        "BO_ -1 Bad: 3 W", "BO_ 2 2Bad: 1 W", "BO_ 2 Bad: 1W"};
    mk_can_message saved;
    memcpy(&saved, &m, sizeof m);
    for (size_t j = 0; j < sizeof bad / sizeof *bad; ++j)
        if (mk_can_parse_message(bad[j], &m) != MK_CAN_INVALID || memcmp(&saved, &m, sizeof m)) return 0;
    mk_can_db db = {0};
    char input[] = "VERSION \"test\"\r\nNS_ :\n    SG_MUL_VAL_\n    SIG_VALTYPE_\n"
        "BO_ 12 Standard: 2 A\n SG_ Word : 0|16@1+ (0.125,0) [0|9999] \"r/min\" B\n"
        "CM_ SG_ 12 Word \"multiline note\nBO_ 999 False: 0 C\";\n"
        "BO_ 2147483660 Extended: 2 B\n SG_ Word : 7|16@0+ (1,0) [0|65535] \"\" B\n"
        "SIG_VALTYPE_ 12 Word : 0;\nVAL_ 12 Word 0 \"Stopped\";";
    if (mk_can_parse(input, &db)) return 0;
    memset(input, 0, sizeof input);
    const mk_can_message *a = mk_can_find(&db, 12, 0), *b = mk_can_find(&db, 12, 1);
    uint8_t payload[] = {0x68,0x13};
    mk_can_value v;
    int ok = a && b && a != b && db.count == 2 && db.signal_count == 2 &&
        text_is(a->name, "Standard") && text_is(b->signals[0].name, "Word") &&
        !mk_can_find(&db, 999, 0) && !mk_can_decode(a, 12, 0, payload, 2, 0, &v) &&
        v.raw == 4968 && v.physical == 621 && !mk_can_decode(b, 12, 1, payload, 2, 0, &v) &&
        v.raw == 0x6813 && mk_can_decode(b, 12, 0, payload, 2, 0, &v) == MK_CAN_INVALID;
    if (ok) ok = !mk_can_parse("BO_ 12 Empty: 0 B\n", &db) &&
                 db.count == 1 && db.signal_count == 0 && db.messages[0].count == 0 &&
                 !mk_can_decode_frame(&db.messages[0], 12, 0, NULL, 0, NULL, 0) &&
                 !mk_can_encode_frame(&db.messages[0], 12, 0, NULL, 0, NULL, 0, MK_CAN_RAW);
    mk_can_free(&db);
    return ok && !db.messages && !db.signals && !db.text && db.count == 0;
}

static int refusals(void)
{
    mk_can_message m = {.id=1, .bytes=2};
    mk_can_signal first = field(0, 8, MK_CAN_INTEL);
    if (mk_can_bind(&m, &first, 1)) return 0;
    mk_can_message old;
    memcpy(&old, &m, sizeof m);
    mk_can_signal overlap[] = {first, field(11, 8, MK_CAN_MOTOROLA)};
    overlap[1].start = 7;
    if (mk_can_bind(&m, overlap, 2) != MK_CAN_INVALID || memcmp(&old, &m, sizeof m)) return 0;
    overlap[1] = field(8, 8, MK_CAN_INTEL);
    overlap[1].mux = MK_CAN_BRANCH;
    if (mk_can_bind(&m, overlap, 2) != MK_CAN_INVALID || memcmp(&old, &m, sizeof m)) return 0;
    overlap[0].mux = MK_CAN_SELECTOR;
    overlap[0].bits = 1;
    overlap[1].branch = 2;
    if (mk_can_bind(&m, overlap, 2) != MK_CAN_INVALID) return 0;
    overlap[1].mux = MK_CAN_SELECTOR;
    if (mk_can_bind(&m, overlap, 2) != MK_CAN_INVALID) return 0;
    overlap[1].mux = MK_CAN_ALWAYS;
    overlap[1].bits = 9;
    if (mk_can_bind(&m, overlap, 2) != MK_CAN_INVALID || memcmp(&old, &m, sizeof m)) return 0;
    uint8_t data[] = {0x55,0x99};
    mk_can_value v, before;
    memset(&v, 0xa5, sizeof v);
    memcpy(&before, &v, sizeof v);
    if (mk_can_decode(&m, 0, 0, data, 2, 0, &v) != MK_CAN_INVALID ||
        mk_can_decode(&m, 1, 1, data, 2, 0, &v) != MK_CAN_INVALID ||
        mk_can_decode(&m, 1, 0, data, 1, 0, &v) != MK_CAN_INVALID ||
        mk_can_decode(&m, 1, 0, data, 2, 1, &v) != MK_CAN_INVALID || memcmp(&v, &before, sizeof v) ||
        mk_can_encode(&m, 1, 0, data, 1, 0, 10) != MK_CAN_INVALID ||
        mk_can_encode_raw(&m, 1, 0, data, 2, 1, 3) != MK_CAN_INVALID || data[0] != 0x55 ||
        data[1] != 0x99) return 0;
    mk_can_signal pair[] = {first, field(8, 8, MK_CAN_INTEL)};
    mk_can_value values[] = {{.physical=7, .raw=7}, {.physical=NAN, .raw=512}};
    mk_can_value copy[2];
    memcpy(copy, values, sizeof copy);
    if (mk_can_bind(&m, pair, 2) ||
        mk_can_encode_frame(&m, 1, 0, data, 2, values, 2, MK_CAN_PHYSICAL) != MK_CAN_INVALID ||
        mk_can_encode_frame(&m, 1, 0, data, 2, values, 2, MK_CAN_RAW) != MK_CAN_INVALID ||
        data[0] != 0x55 || data[1] != 0x99 ||
        mk_can_decode_frame(&m, 1, 0, data, 2, values, 1) != MK_CAN_INVALID ||
        memcmp(copy, values, sizeof copy)) return 0;
    mk_can_db db = {0}, keep;
    if (mk_can_parse("BO_ 3 One: 0 A", &db)) return 0;
    memcpy(&keep, &db, sizeof db);
    const char *bad[] = {"BO_ 4 Bad: 0 A\nBO_ 4 Again: 0 B", "BO_ 4 Same: 0 A\nBO_ 5 Same: 0 B",
        "BO_ 4 Bad: 1 A\nSG_ Big : 0|9@1+ (1,0)[0|1]\"\" A",
        "BO_ 4 Bad: 1 A\nSIG_VALTYPE_ 4 X : 1;", "BO_ 4 Bad: 1 A\nSG_MUL_VAL_ 4 X M 1-2;",
        "SG_ Before : 0|1@1+ (1,0)[0|1]\"\" A", "BO_ 4 Bad: 1 A\nCM_ \"unterminated",
        "BO_ 4 Bad: 1 A\nSG_ X : 0|8@1+ (1,0)[0|1]\"\" A\nSG_ Y : 7|8@0+ (1,0)[0|1]\"\" B"};
    int ok = 1;
    for (size_t j = 0; j < sizeof bad / sizeof *bad; ++j)
        if (mk_can_parse(bad[j], &db) != MK_CAN_INVALID || memcmp(&db, &keep, sizeof db)) { ok = 0; break; }
    mk_can_free(&db);
    return ok;
}

/* DBC editors write signals that belong to no message under a pseudo message 3221225472 */
static int unassigned_signals(void)
{
    const char *text =
        "BO_ 291 Engine: 8 Node\n SG_ Speed : 0|16@1+ (0.25,0) [0|16383.75] \"rpm\" Vector__XXX\n"
        "BO_ 3221225472 VECTOR__INDEPENDENT_SIG_MSG: 0 Vector__XXX\n SG_ Spare : 0|8@1+ (1,0) [0|255] \"\" Vector__XXX\n"
        "BO_ 292 Gear: 1 Node\n SG_ Selected : 0|4@1+ (1,0) [0|15] \"\" Vector__XXX\n";
    mk_can_db db = {0};
    int ok = mk_can_parse(text, &db) == MK_CAN_OK && db.count == 2 && db.signal_count == 2 &&
             mk_can_find(&db, 291, 0) && mk_can_find(&db, 292, 0) && mk_can_find(&db, 292, 0)->count == 1 &&
             text_is(db.signals[1].name, "Selected");
    mk_can_free(&db);
    return ok;
}

int main(void)
{
    CHECK(layouts(MK_CAN_INTEL), "CAN Intel reads and field-preserving writes at every start and width");
    CHECK(layouts(MK_CAN_MOTOROLA), "CAN Motorola sawtooth reads and writes at every start and width");
    CHECK(signed_scaling(), "CAN signed scaling and exact raw words through 64 bits");
    CHECK(ranges(), "CAN quantization, physical bounds, overflow and untouched refusals");
    CHECK(multiplex(), "CAN raw selector, overlapping branches and inactive outputs");
    CHECK(signal_lines(), "CAN DBC signal grammar, order, sign, scaling and mux labels");
    CHECK(message_lines(), "CAN DBC message grammar, standard and extended lookup, complete database");
    CHECK(refusals(), "CAN invalid schema, frame and late definitions preserve caller objects");
    CHECK(unassigned_signals(), "CAN DBC pseudo message 3221225472 for unassigned signals skipped with its signals");
    return wrong;
}
