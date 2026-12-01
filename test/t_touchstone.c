/* Independent wire records exercise both two-port layouts, symmetric triangles,
   legacy line breaks, mode descriptors and noise blocks. RI is compared by its
   binary64 representation, including signed zeros and subnormal frequencies. */
#ifndef _POSIX_C_SOURCE
#define _POSIX_C_SOURCE 200809L
#endif
#include "../include/mk_touchstone.h"
#include "t.h"

static int read_text(const char *s, size_t n, mk_touchstone *out)
{
    FILE *f = fmemopen((void *)s, strlen(s), "r");
    if (!f) return -1;
    int result = mk_touchstone_read(f, n, out);
    fclose(f);
    return result;
}

static char *write_text(const mk_touchstone *d, mk_ts_version v, mk_ts_format fmt, mk_ts_unit unit)
{
    char *text = NULL;
    size_t bytes = 0;
    FILE *f = open_memstream(&text, &bytes);
    if (!f) return NULL;
    int ok = mk_touchstone_write(f, d, v, fmt, unit) == 0;
    if (fclose(f) || !ok) { free(text); return NULL; }
    return text;
}

static double complex make_z(double x, double y)
{
    double a[2] = {x, y};
    double complex z;
    memcpy(&z, a, sizeof z);
    return z;
}

static void round_trips(void)
{
    const size_t ports[] = {1, 2, 5};
    double hz[] = {DBL_TRUE_MIN, 0x1.6348fa34c267ep+13, 0x1.011ee5cfa0cf9p+33, DBL_MAX};
    double ref[] = {37.3, 50.0, 51.6, 68.0, 75.0};
    double complex data[100];
    for (size_t i = 0; i < 100; ++i)
        data[i] = make_z(((double)i - 97.25) / 87.0, ((double)i - 56.5) / 73.0);
    data[0] = make_z(-0.0, -0.0);
    const mk_ts_version versions[] = {MK_TS_V11, MK_TS_V20};
    for (int vi = 0; vi < 2; ++vi)
        for (int fmt = MK_TS_RI; fmt <= MK_TS_DB; ++fmt) {
            size_t mismatched = 0, files = 0;
            double worst = 0.0;
            for (size_t pn = 0; pn < 3; ++pn)
                for (int u = MK_TS_HZ; u <= MK_TS_GHZ; ++u) {
                    size_t n = ports[pn], elements = n * n * 4;
                    mk_touchstone src = {.ports=n, .frequencies=4, .parameter='S', .version=versions[vi],
                                         .hz=hz, .reference=ref, .matrix=data};
                    char *s = write_text(&src, versions[vi], (mk_ts_format)fmt, (mk_ts_unit)u);
                    mk_touchstone got = {0};
                    if (s && !read_text(s, n, &got) && got.ports == n && got.frequencies == 4 &&
                        got.parameter == 'S' && got.version == versions[vi] && got.noise_skipped == 0 &&
                        (int)got.format == fmt && (int)got.unit == u && got.mode == NULL) {
                        ++files;
                        mismatched += memcmp(hz, got.hz, sizeof hz) != 0;
                        mismatched += memcmp(ref, got.reference, n * sizeof *ref) != 0;
                        if (fmt == MK_TS_RI) mismatched += memcmp(data, got.matrix, elements * sizeof *data) != 0;
                        for (size_t k = 0; k < elements; ++k) {
                            double err = cabs(got.matrix[k] - data[k]) / fmax(1.0, cabs(data[k]));
                            worst = isfinite(err) ? fmax(worst, err) : HUGE_VAL;
                        }
                    }
                    free(s);
                    mk_touchstone_free(&got);
                }
            double bound = fmt == MK_TS_RI ? 0.0 : 2e-14;
            CHECK(files == 12 && mismatched == 0 && worst <= bound,
                  "Touchstone %s %s across four units and three port counts: files %zu/12, bit mismatches %zu <= 0, relative error %.3g <= %.3g",
                  vi ? "2.0" : "1.1", fmt == MK_TS_RI ? "RI" : (fmt == MK_TS_MA ? "MA" : "DB"),
                  files, mismatched, worst, bound);
        }

    double complex extremes[] = {0};
    extremes[0] = make_z(-DBL_MAX, DBL_TRUE_MIN);
    mk_touchstone src = {.ports=1, .frequencies=1, .parameter='S', .version=MK_TS_V20, .reference=ref, .hz=hz, .matrix=extremes};
    char *s = write_text(&src, MK_TS_V20, MK_TS_RI, MK_TS_GHZ);
    mk_touchstone got = {0};
    int equal = s && !read_text(s, 0, &got) && !memcmp(got.matrix, extremes, sizeof extremes);
    CHECK(equal, "RI pair with the largest and smallest finite magnitudes: bit-identical %d == 1", equal);
    mk_touchstone_free(&got);
    free(s);
}

static void wire_order(void)
{
    const char *legacy = "! independent record\r\n# kHz RI S R 4 16 ! port order 1,2\r\n"
                         "1 11 1 21 2 12 3 22 4\r\n";
    mk_touchstone d = {0};
    int ok = !read_text(legacy, 2, &d);
    double err = HUGE_VAL;
    if (ok) {
        err = fmax(fabs(d.hz[0] - 1000), fabs(d.reference[1] - 16));
        err = fmax(err, cabs(d.matrix[1] - make_z(12, 3)));
        err = fmax(err, cabs(d.matrix[2] - make_z(21, 2)));
    }
    CHECK(err == 0, "legacy response/stimulus order, inline comments and per-port R: max error %g == 0", err);
    char *s = ok ? write_text(&d, MK_TS_V11, MK_TS_RI, MK_TS_MHZ) : NULL;
    const char *p = s ? strchr(s, '\n') : NULL;
    double v[9];
    int fields = p ? sscanf(p, "%lf%lf%lf%lf%lf%lf%lf%lf%lf", &v[0], &v[1], &v[2], &v[3], &v[4], &v[5], &v[6], &v[7], &v[8]) : 0;
    const double want[] = {0.001, 11, 1, 21, 2, 12, 3, 22, 4};
    err = fields == 9 ? 0 : HUGE_VAL;
    for (int i = 0; i < fields; ++i) err = fmax(err, fabs(v[i] - want[i]));
    CHECK(err == 0, "writer MHz record with independent 11,21,12,22 order: max error %g == 0", err);
    free(s);
    mk_touchstone_free(&d);

    const char *v2 = "[Version] 2.0\n# Hz RI\n[Number of Ports] 2\n[Number of Frequencies] 1\n"
                     "[Two-Port Data Order] 21_12\n[Network Data]\n1 11 1 21\n2 12 3 22 4\n[End]\n";
    ok = !read_text(v2, 0, &d);
    err = ok ? fmax(cabs(d.matrix[1] - make_z(12, 3)), cabs(d.matrix[2] - make_z(21, 2))) : HUGE_VAL;
    CHECK(err == 0, "2.0 explicit 21_12 order and a split pair: max error %g == 0", err);
    mk_touchstone_free(&d);
}

static void polar_records(void)
{
    const char *cases[] = {"# MHz MA\n.25 2 -90\n", "# kHz DB\n250 -20 180\n"};
    const double targets[] = {2.0, 0.1};
    for (size_t k = 0; k < 2; ++k) {
        mk_touchstone d = {0};
        int ok = !read_text(cases[k], 1, &d);
        double complex want = k ? make_z(-targets[k], 0) : make_z(0, -targets[k]);
        double err = ok ? fmax(cabs(d.matrix[0] - want), fabs(d.hz[0] - 250000.0)) : HUGE_VAL;
        CHECK(err <= 3e-16, "%s independent phase and amplitude record: max error %.3g <= 3e-16", k ? "dB" : "MA", err);
        mk_touchstone_free(&d);
    }
}

static void symmetry_modes(void)
{
    const char *lower =
        "[Version] 2.0\n# RI Hz R 60\n[Number of Ports] 3\n[Matrix Format] Lower\n"
        "[Reference]\n40 40\n75\n[Begin Information]\nproject-specific information\n[End Information]\n"
        "[Mixed-Mode Order] d1,2 S3\nC1,2\n[Number of Frequencies] 1\n[Network Data]\n"
        "1 11 1 21 2 22 3 31 4 32 5 33 6\n[End]";
    const char *upper =
        "[Version] 2.0\n# RI Hz\n[Number of Ports] 3\n[Matrix Format] Upper\n"
        "[Reference] 40 40 75\n[Mixed-Mode Order] D1,2 S3 C1,2\n[Number of Frequencies] 1\n"
        "[Network Data]\n1 11 1 21 2 31 4 22 3 32 5 33 6\n[End]\n";
    double complex expected[9] = {make_z(11,1), make_z(21,2), make_z(31,4), make_z(21,2), make_z(22,3),
                                  make_z(32,5), make_z(31,4), make_z(32,5), make_z(33,6)};
    const char *cases[] = {lower, upper};
    for (int k = 0; k < 2; ++k) {
        mk_touchstone d = {0}, again = {0};
        int ok = !read_text(cases[k], 0, &d);
        char *s = ok ? write_text(&d, MK_TS_V20, MK_TS_RI, MK_TS_HZ) : NULL;
        ok = s && !read_text(s, 0, &again) && d.mode && again.mode;
        double err = ok ? 0 : HUGE_VAL;
        if (ok) {
            for (int i = 0; i < 9; ++i) err = fmax(err, cabs(again.matrix[i] - expected[i]));
            const char kinds[] = "DSC";
            const size_t ports[] = {1, 3, 1}, others[] = {2, 0, 2};
            for (int i = 0; i < 3; ++i)
                if (again.mode[i].kind != kinds[i] || again.mode[i].port != ports[i] || again.mode[i].other != others[i]) err = HUGE_VAL;
            if (again.reference[0] != 40 || again.reference[2] != 75) err = HUGE_VAL;
        }
        CHECK(err == 0, "%s triangle, complex symmetry and mixed-mode axes: max error %g == 0", k ? "upper" : "lower", err);
        free(s);
        mk_touchstone_free(&d);
        mk_touchstone_free(&again);
    }
}

static void noise(void)
{
    const char *legacy = "#\n1 1 0 0 0 0 0 1 0\n2 1 0 0 0 0 0 1 0\n"
                         "2 .5 .3 90 .2 ! first noise equals last network frequency\n3 .6 .3 60 .2\n";
    const char *modern = "[Version] 2.0\n#\n[Number of Ports] 2\n[Two-Port Data Order] 12_21\n"
                         "[Number of Frequencies] 2\n[Number of Noise Frequencies] 2\n[Network Data]\n"
                         "1 1 0 0 0 0 0 1 0\n2 1 0 0 0 0 0 1 0\n[Noise Data]\n"
                         "2 .5 .3 90 .2\n3 .6 .3 60 .2\n[End]\n";
    const char *cases[] = {legacy, modern};
    for (int k = 0; k < 2; ++k) {
        mk_touchstone d = {0};
        int ok = !read_text(cases[k], 2, &d) && d.frequencies == 2 && d.hz[1] == 2e9 &&
                 d.format == MK_TS_MA && d.parameter == 'S' && d.reference[1] == 50;
        CHECK(ok && d.noise_skipped == 2, "%s noise rows skipped %zu == 2, network points %zu == 2, defaults correct %d == 1",
              k ? "2.0" : "1.1", d.noise_skipped, d.frequencies, ok);
        mk_touchstone_free(&d);
    }
}

static void normalized(void)
{
    const char types[] = "SZYHG";
    const double scale[][4] = {{1,1,1,1}, {4,8,8,16}, {.25,.125,.125,.0625}, {4,.5,.5,.0625}, {.25,2,2,16}};
    double hz[] = {1000}, r[] = {4,16};
    double complex raw[] = {make_z(1,2), make_z(3,4), make_z(5,6), make_z(7,8)};
    for (size_t p = 0; p < 5; ++p) {
        mk_touchstone src = {.ports=2, .frequencies=1, .parameter=types[p], .version=MK_TS_V11, .reference=r, .hz=hz, .matrix=raw};
        mk_touchstone phys = {0}, back = {0};
        char *v2 = write_text(&src, MK_TS_V20, MK_TS_RI, MK_TS_HZ);
        int ok = v2 && !read_text(v2, 0, &phys);
        char *v1 = ok ? write_text(&phys, MK_TS_V11, MK_TS_RI, MK_TS_HZ) : NULL;
        ok = v1 && !read_text(v1, 2, &back);
        double err = ok ? 0 : HUGE_VAL;
        if (ok)
            for (size_t k = 0; k < 4; ++k) {
                err = fmax(err, cabs(phys.matrix[k] - raw[k] * scale[p][k]));
                err = fmax(err, cabs(back.matrix[k] - raw[k]));
            }
        CHECK(err == 0, "%c file normalization across versions, R = 4 and 16 ohms: max error %g == 0", types[p], err);
        free(v1); free(v2);
        mk_touchstone_free(&phys);
        mk_touchstone_free(&back);
    }
}

static void line_lengths(void)
{
    double hz[] = {1}, r[] = {1,2,3,4,5};
    double complex matrix[25] = {0};
    mk_touchstone d = {.ports=5, .frequencies=1, .parameter='Z', .version=MK_TS_V11, .reference=r, .hz=hz, .matrix=matrix};
    char *s = write_text(&d, MK_TS_V11, MK_TS_RI, MK_TS_HZ);
    char *line = s ? strchr(s, '\n') : NULL;
    size_t rows = 0, wrong_lengths = 0;
    while (line && *++line) {
        char *next = strchr(line, '\n');
        if (!next) break;
        *next = '\0';
        size_t fields = 0;
        for (char *p = line; *p;) {
            char *end;
            (void)strtod(p, &end);
            if (end == p) break;
            ++fields;
            p = end;
        }
        size_t want = rows % 2 ? 2 : (rows == 0 ? 9 : 8);
        wrong_lengths += fields != want;
        ++rows;
        line = next;
    }
    CHECK(rows == 10 && !wrong_lengths, "five-port legacy rows wrapped after four pairs: lines %zu == 10, incorrect lengths %zu == 0", rows, wrong_lengths);
    free(s);
}

static void invalid_inputs(void)
{
    const char *bad[] = {
        "[Version] 2.0\n# RI\n[Number of Ports] 1\n[Number of Frequencies] 1\n[Network Data]\n1 2 0\n",
        "[Version] 2.0\n# RI\n[Number of Ports] 2\n[Number of Frequencies] 1\n[Network Data]\n1 2 0 2 0 2 0 2 0\n[End]",
        "[Version] 2.0\n# RI\n[Number of Ports] 1\n[Number of Frequencies] 2\n[Network Data]\n1 2 0\n[End]",
        "[Version] 2.0\n# RI\n[Number of Ports] 1\n[Number of Frequencies] 18446744073709551616\n[Network Data]\n1 2 0\n[End]",
        "[Version] 2.0\n# RI\n[Number of Ports] 1\n[Number of Frequencies] 1\n[Reference] -3\n[Network Data]\n1 2 0\n[End]",
        "[Version] 2.0\n# RI\n[Number of Ports] 1\n[Number of Frequencies] 1\n[Mixed-Mode Order] C1,2\n[Network Data]\n1 2 0\n[End]",
        "# RI\n1 0 1 0 2 0 3 0 4\n2 0 1 0 2 0 3 0\n",
        "# RI\n1 0 1 0 2 0 3 0 4\n1 0 1 0 2 0 3 0 4\n",
        "# RI\n1 NaN 0 0 0 0 0 0 0\n",
        "# Hz MHz RI\n1 0 0 0 0 0 0 0 0\n"
    };
    mk_touchstone keep = {0};
    int good = !read_text("# RI\n1 1 2\n", 1, &keep);
    double complex *old = keep.matrix;
    size_t failures = 0, total = sizeof bad / sizeof bad[0];
    for (size_t i = 0; i < total; ++i)
        if (read_text(bad[i], 2, &keep) == 0 || keep.matrix != old) ++failures;
    CHECK(good && !failures, "malformed records and atomic read failure: incorrect accepts or replacements %zu/%zu == 0", failures, total);
    mk_touchstone_free(&keep);
}

int main(void)
{
    round_trips();
    wire_order();
    polar_records();
    symmetry_modes();
    noise();
    normalized();
    line_lengths();
    invalid_inputs();
    return wrong;
}
