/* mathkit: quadrature on the hexahedron [-1, 1]^3 with fewer points than Gauss-Legendre products of the same degree:
   fully symmetric rules, every weight positive and every point strictly inside, of odd degree 1 to 21 with 1, 8, 14, 34, 58, 90, 148, 199, 282, 369 and 495
   points, against 1, 8, 27, 64, 125, 216, 343, 512, 729, 1000 and 1331 for the products. Each rule is exact for every
   polynomial of total degree up to its own, and invariant under the cube's 48 symmetries. mk_hex_map carries a rule onto
   a trilinear hexahedron: each point through the shape functions, each weight times the determinant of the map's
   Jacobian there. Header only, C23.

   Where the rules come from: degree 1 is the centre, 3 Gauss's 2^3 points (+-1/sqrt 3)^3 (with positive weights inside:
   6 points on the axes are exact to degree 3 only on the faces, at distance 1), 5 Hammer and Stroud's closed form, the
   rest the solutions of the moment equations with the fewest points a search found. An integrand averaged over the 48
   symmetries is a combination of symmetrised products of even Legendre polynomials, P_2i(x) P_2j(y) P_2k(z) with i >= j
   >= k; a symmetric rule is exact to degree p when it gives 8 for the constant and 0 for each other one with 2 (i + j + k)
   <= p. That is 7 equations at degree 7 and 67 at degree 21, for each orbit's weight and 0 to 3 coordinates. How many
   orbits of each type can do it is a matter of counting; test/search_hexq.c tries those numbers of orbits from random
   starts, and test/gen_hexq.c polishes what it found and writes the table. No smaller rule is claimed not to exist.

   Which to use: a product of n Gauss-Legendre points a direction is exact up to degree 2n - 1 in each variable on its
   own (x^a y^b z^c, a, b, c <= 2n - 1), a symmetric rule of degree p up to a + b + c <= p. The symmetric rules need
   fewer points for what is smooth in space (a function of x, y, z on a hexahedron near a parallelepiped); the products
   for what is a product a variable at a time, as the shape functions of a hexahedral element are: a mass matrix's
   N_i N_j has degree 2 in each variable, so 2^3 points integrate it on a parallelepiped where a symmetric rule needs
   degree 6 (34 points). On a trilinear hexahedron x(r) has degree up to 3 in all and 1 in each variable, and det J up
   to 4 in all and 2 in each (its terms of degree 5 and 6 are triple products with a vector repeated), so every rule
   here but the centre integrates the volume exactly, and a polynomial of degree q in x needs total degree 3q + 4 from
   a symmetric rule, q + 2 in each variable from a product. */
#ifndef MK_HEXQ_H
#define MK_HEXQ_H
#include <math.h>
#include <stddef.h>

/* Degrees 9, 11, 13, 17 and 19 equal the rules published by Witherden and Vincent and by Diallo and Worku (references
   in the README); these were found independently by the search in test/search_hexq.c, and degrees 7, 15 and 21 are
   new. */
/* BEGIN generated hexahedron rules */
/* the orbits: {type, a, b, c, w}, the generator's coordinates and the weight of each of its points. Types by their
   point counts: 1 (0, 0, 0), 6 (a, 0, 0), 8 (a, a, a), 12 (a, a, 0), 24 (a, b, 0), 25 (a, a, b; 24 points), 48
   (a, b, c). Made by test/gen_hexq.c, which solves the moment equations to 1e-30 and rounds. */
static const double mk_hexq_orb_[][5] = {
    /* degree 1: 1 point */
    {1, 0, 0, 0, 8},
    /* degree 3: 8 points */
#if defined(MK_MUTATE) && MK_MUTATE == 929
    {8, 0.70710678118654757, 0.70710678118654757, 0.70710678118654757, 1}, /* planted fault: 1/sqrt 2 for 1/sqrt 3 */
#else
    {8, 0.57735026918962573, 0.57735026918962573, 0.57735026918962573, 1},
#endif
    /* degree 5: 14 points */
    {6, 0.79582242575422146, 0, 0, 0.88642659279778391},
    {8, 0.75878691063932813, 0.75878691063932813, 0.75878691063932813, 0.33518005540166207},
    /* degree 7: 34 points */
    {6, 0.92242138073675206, 0, 0, 0.30234632489893487},
    {8, 0.40531014142250926, 0.40531014142250926, 0.40531014142250926, 0.40539476102267696},
    {8, 0.73068758694643987, 0.73068758694643987, 0.73068758694643987, 0.23154914430491053},
    {12, 0.93123768267948881, 0.93123768267948881, 0, 0.090864233998807581},
    /* degree 9: 58 points */
    {6, 0.61368146959170899, 0, 0, 0.43327499574965456},
    {8, 0.56411080702003003, 0.56411080702003003, 0.56411080702003003, 0.1988598381440235},
    {8, 0.87009978466197591, 0.87009978466197591, 0.87009978466197591, 0.050148795299349028},
    {12, 0.87768712325767828, 0.87768712325767828, 0, 0.09178980613617764},
    {25, 0.43226790263086218, 0.43226790263086218, 0.93853042186467173, 0.096116803513373372},
    /* degree 11: 90 points */
    {6, 0.81261433409962647, 0, 0, 0.20247707361280018},
    {8, 0.31339340451605474, 0.31339340451605474, 0.31339340451605474, 0.21599204525496912},
    {8, 0.60167526419826267, 0.60167526419826267, 0.60167526419826267, 0.11753834795645628},
    {8, 0.85545576101776, 0.85545576101776, 0.85545576101776, 0.044643912078829243},
    {12, 0.73466828699700804, 0.73466828699700804, 0, 0.14519934586011571},
    {25, 0.45079993511450944, 0.45079993511450944, 0.96509966551271031, 0.061441994097835337},
    {25, 0.94124485721060325, 0.94124485721060325, 0.35390281459663014, 0.022614296138821884},
    /* degree 13: 148 points */
    {6, 0.41808910296911261, 0, 0, 0.15063366553822996},
    {6, 0.99348898061389235, 0, 0, 0.028698606071616291},
    {8, 0.67141064619206547, 0.67141064619206547, 0.67141064619206547, 0.070829806763530609},
    {8, 0.89372539423507846, 0.89372539423507846, 0.89372539423507846, 0.020742403134045701},
    {24, 0.90212575093967917, 0.51568880711009191, 0, 0.073394508830556746},
    {25, 0.31253085867896996, 0.31253085867896996, 0.66534393179454865, 0.10982417038713276},
    {25, 0.62304374476702051, 0.62304374476702051, 0.98874940925006716, 0.02275296671608968},
    {25, 0.8367587983561473, 0.8367587983561473, 0.30516670710045019, 0.043533455123935839},
    {25, 0.97066864750138926, 0.97066864750138926, 0.33744196399702647, 0.0084710944072979768},
    /* degree 15: 199 points */
    {1, 0, 0, 0, 0.076373394191897523},
    {6, 0.91533104595202208, 0, 0, 0.068697052693550698},
    {8, 0.21941710219116706, 0.21941710219116706, 0.21941710219116706, 0.061270063608692957},
    {8, 0.63552491728659743, 0.63552491728659743, 0.63552491728659743, 0.073482877828215873},
    {8, 0.96060786771405182, 0.96060786771405182, 0.96060786771405182, 0.0028264647026335853},
    {12, 0.49478610616654528, 0.49478610616654528, 0, 0.097694708309460865},
    {12, 0.99993010620364753, 0.99993010620364753, 0, 0.0022757544907463802},
    {24, 0.99570756814578709, 0.61008425842138103, 0, 0.019764566696211301},
    {25, 0.78610511867931254, 0.78610511867931254, 0.17434214620877564, 0.042946315879168522},
    {25, 0.42696734634543149, 0.42696734634543149, 0.89507284508499074, 0.056091007296396364},
    {25, 0.25091492318972397, 0.25091492318972397, 0.68774022486142772, 0.060219080256095452},
    {25, 0.92324153051472302, 0.92324153051472302, 0.40266655080804231, 0.0190345022001881},
    {25, 0.75278484997656436, 0.75278484997656436, 0.95969423458287473, 0.019076339627272437},
    /* degree 17: 282 points */
    {6, 0.71008235285959687, 0, 0, 0.033445307885139768},
    {6, 0.35190500364788307, 0, 0, 0.079926098169626036},
    {6, 0.93069554081648487, 0, 0, 0.044903349044561766},
    {8, 0.57666907004245138, 0.57666907004245138, 0.57666907004245138, 0.060933352175182642},
    {8, 0.8487663753409882, 0.8487663753409882, 0.8487663753409882, 0.015228356594620587},
    {8, 0.30952644294065429, 0.30952644294065429, 0.30952644294065429, 0.052687995638446568},
    {12, 0.90748215637150531, 0.90748215637150531, 0, 0.0068159344897934532},
    {12, 0.50980213268035968, 0.50980213268035968, 0, 0.064355770283421918},
    {24, 0.99698436144103175, 0.80159263191407049, 0, 0.0094340297342819807},
    {25, 0.94023687492012731, 0.94023687492012731, 0.41765569646528411, 0.011136768436389865},
    {25, 0.97588591603147357, 0.97588591603147357, 0.80943877522479724, 0.0026289161673081138},
    {25, 0.79475738455728384, 0.79475738455728384, 0.43654102397071876, 0.030786919649279789},
    {25, 0.27667333362899776, 0.27667333362899776, 0.71166605735320954, 0.055410661340626027},
    {25, 0.35299523230663471, 0.35299523230663471, 0.97285220611708856, 0.021506885495630096},
    {25, 0.66973453428082752, 0.66973453428082752, 0.96120467591702907, 0.017572949676695145},
    {48, 0.86371368721929542, 0.59620186439605671, 0.17093569831557262, 0.033375880101133071},
    /* degree 19: 369 points */
    {1, 0, 0, 0, 0.079663131039108229},
    {6, 0.9019798255925161, 0, 0, 0.032770237887879798},
    {6, 0.98457354096414051, 0, 0, 0.007074905361908192},
    {8, 0.24932345864498015, 0.24932345864498015, 0.24932345864498015, 0.067437301826219487},
    {8, 0.51746374464122202, 0.51746374464122202, 0.51746374464122202, 0.054391536889165926},
    {8, 0.85067277428357191, 0.85067277428357191, 0.85067277428357191, 0.0097310845622688141},
    {8, 0.9524956600225255, 0.9524956600225255, 0.9524956600225255, 0.0022861740130775553},
    {12, 0.4806269006071287, 0.4806269006071287, 0, 0.066085069030738894},
    {12, 0.8822894320580551, 0.8822894320580551, 0, 0.016880388478200666},
    {12, 0.99484221059441436, 0.99484221059441436, 0, 0.0019084618655330916},
    {24, 0.90623011524714037, 0.53713065569682361, 0, 0.032162195742904402},
    {25, 0.10144229667231741, 0.10144229667231741, 0.6073844216572164, 0.02376446568011795},
    {25, 0.30141032550471408, 0.30141032550471408, 0.77745069383894461, 0.049676708893326114},
    {25, 0.31285934877386928, 0.31285934877386928, 0.98099757128023723, 0.012570754064612191},
    {25, 0.57358988690120416, 0.57358988690120416, 0.91562651357417968, 0.023049996222703126},
    {25, 0.70958720331120428, 0.70958720331120428, 0.24740153141946608, 0.039245554555260832},
    {25, 0.78573482213549084, 0.78573482213549084, 0.986903657078949, 0.0048930745035325393},
    {25, 0.79687173661143973, 0.79687173661143973, 0.56651389492392845, 0.01723717598633092},
    {25, 0.91412912639814004, 0.91412912639814004, 0.37955553665922936, 0.0093287021601848354},
    {25, 0.96067690885370005, 0.96067690885370005, 0.62995097257762178, 0.0041927978412337596},
    {48, 0.98470388343978266, 0.75237956861206301, 0.27987569993323042, 0.0084394996466182828},
    /* degree 21: 495 points */
    {1, 0, 0, 0, 0.058052577433906488},
    {6, 0.7657412765427527, 0, 0, 0.038411202303750072},
    {6, 0.99998792118327584, 0, 0, 0.0060799522357977585},
    {6, 0.37554029006874878, 0, 0, 0.025020300305233008},
    {8, 0.95216686468291745, 0.95216686468291745, 0.95216686468291745, 0.0019271310349237183},
    {8, 0.49159625899517007, 0.49159625899517007, 0.49159625899517007, 0.03371985281408222},
    {8, 0.84378825131046442, 0.84378825131046442, 0.84378825131046442, 0.010242857697440176},
    {8, 0.7201606316364122, 0.7201606316364122, 0.7201606316364122, 0.013319713838502037},
    {12, 0.30905913015443631, 0.30905913015443631, 0, 0.036224773374249494},
    {12, 0.83576693725587359, 0.83576693725587359, 0, 0.012444610653674732},
    {12, 0.9486624036347272, 0.9486624036347272, 0, 0.0069288061093252373},
    {24, 0.41797275522995558, 0.74714630208311006, 0, 0.03534390341773308},
    {24, 0.52130176669707307, 0.97983284178915442, 0, 0.01022705437422862},
    {25, 0.89392866851430475, 0.89392866851430475, 0.53742137175895066, 0.011083242988145312},
    {25, 0.21993946644795681, 0.21993946644795681, 0.92169197807158965, 0.022311141416704507},
    {25, 0.42634338645754088, 0.42634338645754088, 0.8224457753462967, 0.024672934812295624},
    {25, 0.43888685410605205, 0.43888685410605205, 0.98252703480684345, 0.0071947296128266561},
    {25, 0.73471415634767157, 0.73471415634767157, 0.4590541222249046, 0.020198833509163287},
    {25, 0.80408975052413934, 0.80408975052413934, 0.99964730803560842, 0.0023050843545087524},
    {25, 0.63755358852882149, 0.63755358852882149, 0.94332765685669018, 0.013141842812557166},
    {25, 0.2329791470367126, 0.2329791470367126, 0.54487546769078665, 0.04138774200903015},
    {25, 0.60681287772509718, 0.60681287772509718, 0.20476862577463883, 0.02612348360224373},
    {25, 0.96094245099268771, 0.96094245099268771, 0.72940802654174564, 0.0025755206593643795},
    {25, 0.98934433109872544, 0.98934433109872544, 0.42434162270786435, 0.0010945685118492038},
    {48, 0.884394170627398, 0.67162933165622707, 0.20259941903673021, 0.017377591098377661},
    {48, 0.98061623257797514, 0.81544094968158709, 0.29934528647535341, 0.0067928672106893854},
};
/* each rule: its degree, its point count, its first orbit and its number of orbits */
static const int mk_hexq_rules_[][4] = {
    {1, 1, 0, 1},
    {3, 8, 1, 1},
    {5, 14, 2, 2},
    {7, 34, 4, 4},
    {9, 58, 8, 5},
    {11, 90, 13, 7},
    {13, 148, 20, 9},
    {15, 199, 29, 13},
    {17, 282, 42, 16},
    {19, 369, 58, 21},
    {21, 495, 79, 26},
};
#define MK_HEXQ_MAXDEG 21 /* the highest degree with a rule here */
#define MK_HEXQ_MAXPTS 495 /* the most points a rule has */
/* END generated hexahedron rules */

#if defined(MK_MUTATE)
/* planted faults in orbit k of the rule of the degree given, n orbits before the rule's first */
static inline void mk_hexq_fault_(int degree, int k, int n, double o[5])
{
    if (MK_MUTATE == 920 && degree == 21 && k == 2) o[1] = round(o[1] * 1e10) / 1e10; /* a coordinate not polished */
    if (MK_MUTATE == 921 && degree == 13 && k == 1) o[4] = round(o[4] * 1e10) / 1e10; /* a weight not polished */
    if (MK_MUTATE == 3420 && degree == 5 && k == 1) o[1] = o[2] = o[3] = 0.7745966692414834; /* sqrt(3/5) for sqrt(19/33) */
    if (MK_MUTATE == 3421 && degree == 7 && k < 2) o[4] = mk_hexq_orb_[n + (k ^ 1)][4]; /* two orbits' weights exchanged */
    if (MK_MUTATE == 3422 && degree == 9 && o[0] > 24 && o[0] < 26) { const double a = o[1]; o[1] = o[2] = o[3], o[3] = a; } /* (b, b, a) for (a, a, b) */
    if (MK_MUTATE == 3425 && degree == 11 && k == 0) o[1] = 2 - o[1]; /* a point outside */
    if (MK_MUTATE == 3427 && degree == 19) o[4] *= 1 + 0x1p-40; /* the weights' sum not 8 */
}
#endif

/* an orbit's points, in the order of the 6 permutations of its generator and then the 8 sign patterns, each point
   once */
static inline int mk_hexq_orbit_(const double *o, double p[][3], double w[], int at)
{
    static const int perm[6][3] = {{0, 1, 2}, {0, 2, 1}, {1, 0, 2}, {1, 2, 0}, {2, 0, 1}, {2, 1, 0}};
    const double g[3] = {o[1], o[2], o[3]};
    int n = 0;
    for (int i48 = 0; i48 < 48; i48++) {
#if defined(MK_MUTATE) && MK_MUTATE == 3428
        const int k = i48 % 6, sg = i48 / 6; /* planted fault: the permutations inside the signs, another order */
#else
        const int k = i48 / 8, sg = i48 % 8;
#endif
        double x[3];
        for (int c = 0; c < 3; c++) x[c] = (sg >> c & 1) ? -g[perm[k][c]] : g[perm[k][c]];
#if defined(MK_MUTATE) && MK_MUTATE == 922
        x[2] = g[perm[k][2]]; /* planted fault: the third coordinate's sign never turned */
#endif
        int seen = 0;
        for (int i = 0; i < n && !seen; i++) seen = p[at + i][0] == x[0] && p[at + i][1] == x[1] && p[at + i][2] == x[2];
        if (seen) continue;
        p[at + n][0] = x[0], p[at + n][1] = x[1], p[at + n][2] = x[2], w[at + n] = o[4];
        n++;
    }
    return n;
}

/* the rule of the fewest points with at least the degree asked (1, 8, 14, 34, 58, 90, 148, 199, 282, 369 or 495 points
   for degrees up to 1, 3, ..., 21): points p[i] in [-1, 1]^3, weights w[i] summing to 8; the count returned. p and w
   both NULL: the count only, nothing written; one of them NULL and not the other: 0. A degree below 1 gives the centre;
   past MK_HEXQ_MAXDEG the count is 0 and nothing is written (a product of mk_gauss_legendre's points serves any
   degree). A zero coordinate is +0, never -0. */
static inline int mk_hex_rule(int degree, double p[][3], double w[])
{
#if defined(MK_MUTATE) && MK_MUTATE == 928
    if (degree > MK_HEXQ_MAXDEG) degree = MK_HEXQ_MAXDEG; /* planted fault: past the highest degree, the highest rule */
#endif
    if (degree > MK_HEXQ_MAXDEG) return 0;
    int r = 0;
#if defined(MK_MUTATE) && MK_MUTATE == 923
    while (mk_hexq_rules_[r][0] < degree - 1) r++; /* planted fault: a rule one degree short */
#else
    while (mk_hexq_rules_[r][0] < degree) r++;
#endif
    if (!p && !w) {
#if defined(MK_MUTATE) && MK_MUTATE == 927
        return (mk_hexq_rules_[r][0] + 1) / 2 * ((mk_hexq_rules_[r][0] + 1) / 2) * ((mk_hexq_rules_[r][0] + 1) / 2); /* planted fault: the product's count */
#else
        return mk_hexq_rules_[r][1];
#endif
    }
    if (!p || !w) return 0;
    int n = 0, first = mk_hexq_rules_[r][2], orbits = mk_hexq_rules_[r][3];
#if defined(MK_MUTATE) && MK_MUTATE == 3423
    if (r == 8) orbits--; /* planted fault: degree 17's last orbit left out */
#endif
#if defined(MK_MUTATE) && MK_MUTATE == 3424
    if (r == 7) first--; /* planted fault: degree 15's orbits from one too early */
#endif
    for (int o = first; o < first + orbits; o++) {
#if defined(MK_MUTATE)
        double bad[5];
        for (int i = 0; i < 5; i++) bad[i] = mk_hexq_orb_[o][i];
        mk_hexq_fault_(mk_hexq_rules_[r][0], o - first, first, bad);
#if MK_MUTATE == 3426
        if (r == 3 && o == first) bad[4] *= 2, n += mk_hexq_orbit_(bad, p, w, n), bad[4] *= -0.5; /* planted fault: degree 7's first orbit twice, weights 2 w and -w: as exact, but not positive */
#endif
        n += mk_hexq_orbit_(bad, p, w, n);
#else
        n += mk_hexq_orbit_(mk_hexq_orb_[o], p, w, n);
#endif
    }
    return n;
}

/* rule (p, w, n points on [-1, 1]^3) onto the trilinear hexahedron of nodes X: node i at the corner (+-1, +-1, +-1)
   of the usual order, (-1,-1,-1) (1,-1,-1) (1,1,-1) (-1,1,-1) at -1 then the same four at +1 in the third coordinate;
   P[i] the point's place, W[i] = w[i] det J there. The map is formed from the corners relative to corner 0, X_k - X_0
   (the shape functions sum to 1 and their derivatives to 0): x(r) = X_0 + sum N_k (X_k - X_0), J = sum (X_k - X_0)
   dN_k / dr. So an element moved by an offset that keeps its corners' differences gives the same weights bit for bit
   and its places moved, each rounded once, however far from the origin. 0, or -1 when n < 0 or det J at one of the n
   points is not above 0 or not finite (flat, inverted or not finite there; every point is still written). Only the
   points given are checked: det J of a trilinear map is quadratic in each variable, so an element inverted near a
   corner, between the points, returns 0. P and W may be p and w themselves (in place). */
static inline int mk_hex_map(const double X[8][3], int n, const double p[][3], const double w[], double P[][3], double W[])
{
    if (n < 0) return -1;
    static const double s[8][3] = {{-1, -1, -1}, {1, -1, -1}, {1, 1, -1}, {-1, 1, -1}, {-1, -1, 1}, {1, -1, 1}, {1, 1, 1}, {-1, 1, 1}};
    double D[8][3], o[3];
    for (int u = 0; u < 3; u++) o[u] = X[0][u];
#if defined(MK_MUTATE) && MK_MUTATE == 990
    for (int u = 0; u < 3; u++) o[u] = 0; /* planted fault: the map from the corners as given, not relative to corner 0 */
#endif
    for (int k = 0; k < 8; k++)
        for (int u = 0; u < 3; u++) D[k][u] = X[k][u] - o[u];
    int bad = 0;
    for (int i = 0; i < n; i++) {
        const double r[3] = {p[i][0], p[i][1], p[i][2]};
        double J[3][3] = {{0}}, x[3] = {0};
        for (int k = 0; k < 8; k++) {
#if defined(MK_MUTATE) && MK_MUTATE == 925
            const int kk = k == 2 ? 3 : k == 3 ? 2 : k; /* planted fault: nodes 2 and 3 swapped in the derivatives */
#else
            const int kk = k;
#endif
            const double a = 1 + s[k][0] * r[0], b = 1 + s[k][1] * r[1], c = 1 + s[k][2] * r[2];
            const double N = 0.125 * a * b * c, d[3] = {0.125 * s[kk][0] * b * c, 0.125 * s[kk][1] * a * c, 0.125 * s[kk][2] * a * b};
            for (int u = 0; u < 3; u++) {
#if defined(MK_MUTATE) && MK_MUTATE == 997
                x[u] += N * X[k][u]; /* planted fault: the places from the corners as given */
#else
                x[u] += N * D[k][u];
#endif
                for (int v = 0; v < 3; v++) J[u][v] += D[k][u] * d[v]; /* J[u][v] = d x_u / d r_v */
            }
        }
#if defined(MK_MUTATE) && MK_MUTATE == 997
        for (int u = 0; u < 3; u++) x[u] -= o[u]; /* (so that adding corner 0 below gives them back as summed) */
#endif
        const double det = J[0][0] * (J[1][1] * J[2][2] - J[1][2] * J[2][1]) - J[0][1] * (J[1][0] * J[2][2] - J[1][2] * J[2][0]) +
                           J[0][2] * (J[1][0] * J[2][1] - J[1][1] * J[2][0]);
#if defined(MK_MUTATE) && MK_MUTATE == 924
        if (!(fabs(det) > 0 && isfinite(det))) bad = 1; /* planted fault: an inverted element taken */
#else
        if (!(det > 0 && isfinite(det))) bad = 1;
#endif
        P[i][0] = o[0] + x[0], P[i][1] = o[1] + x[1], P[i][2] = o[2] + x[2];
#if defined(MK_MUTATE) && MK_MUTATE == 926
        W[i] = w[i]; /* planted fault: the weight without the determinant */
#else
        W[i] = w[i] * det;
#endif
    }
    return bad ? -1 : 0;
}
#endif
