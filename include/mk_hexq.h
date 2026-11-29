/* mathkit: quadrature on the hexahedron [-1, 1]^3 with fewer points than Gauss-Legendre products of the same degree:
   fully symmetric rules, every weight positive and every point strictly inside, of odd degree 1 to 21 with 1, 8, 14,
   34, 58, 90, 148, 199, 282, 369 and 495 points, against 1, 8, 27, 64, 125, 216, 343, 512, 729, 1000 and 1331 for the
   products. Degree 5 to 11 are Witherden and Vincent's (2015), 13 to 21 Diallo and Worku's (2026); degree 1 the centre
   and 3 the 8 points (+-1/sqrt 3)^3, Gauss's 2^3 (the fewest with positive weights inside: a 6-point rule of degree 3
   has its points on the faces). Each rule is exact for every polynomial of total degree up to its own, and invariant
   under the cube's 48 symmetries. mk_hex_map carries a rule onto a trilinear hexahedron: each point through the shape
   functions, each weight times the determinant of the map's Jacobian there. Header only, C23.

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

#define MK_HEXQ_MAXDEG 21 /* the highest degree with a rule here */
#define MK_HEXQ_MAXPTS 495 /* the most points a rule has */

/* the orbits: {type, a, b, c, w}, the generator's coordinates and the weight of each of its points. Types by their
   point counts: 1 (0, 0, 0), 6 (a, 0, 0), 8 (a, a, a), 12 (a, a, 0), 24 (a, b, 0), 25 (a, a, b; 24 points), 48
   (a, b, c).
   The published points (38 and 78 digits) rounded to the nearest doubles; their degrees checked in 113-bit arithmetic
   (every monomial within 2e-32, and one of the next degree off). */
static const double mk_hexq_orb_[][5] = {
    /* degree 1: 1 point */
    {1, 0, 0, 0, 8},
    /* degree 3: 8 points */
#if defined(MK_MUTATE) && MK_MUTATE == 929
    {8, 0.70710678118654757, 0.70710678118654757, 0.70710678118654757, 1}, /* planted fault: 1/sqrt 2 for 1/sqrt 3 */
#else
    {8, 0.57735026918962573, 0.57735026918962573, 0.57735026918962573, 1},
#endif
    /* degree 5 to 11: Witherden and Vincent's rules as PyFR 1.10.0 publishes them (pyfr/quadrules/hex), the
       values rounded to doubles, under PyFR's licence:

       Copyright (c) 2012–2020 Imperial College London

       All rights reserved.

       Redistribution and use in source and binary forms, with or without
       modification, are permitted provided that the following conditions are met:

         a. Redistributions of source code must retain the above copyright notice,
            this list of conditions and the following disclaimer.
         b. Redistributions in binary form must reproduce the above copyright
            notice, this list of conditions and the following disclaimer in the
            documentation and/or other materials provided with the distribution.
         c. Neither the name of PyFR nor the names of its contributors
            may be used to endorse or promote products derived from this software
            without specific prior written permission.


       THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS "AS IS"
       AND ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT LIMITED TO, THE
       IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS FOR A PARTICULAR PURPOSE
       ARE DISCLAIMED. IN NO EVENT SHALL THE REGENTS OR CONTRIBUTORS BE LIABLE FOR
       ANY DIRECT, INDIRECT, INCIDENTAL, SPECIAL, EXEMPLARY, OR CONSEQUENTIAL
       DAMAGES (INCLUDING, BUT NOT LIMITED TO, PROCUREMENT OF SUBSTITUTE GOODS OR
       SERVICES; LOSS OF USE, DATA, OR PROFITS; OR BUSINESS INTERRUPTION) HOWEVER
       CAUSED AND ON ANY THEORY OF LIABILITY, WHETHER IN CONTRACT, STRICT
       LIABILITY, OR TORT (INCLUDING NEGLIGENCE OR OTHERWISE) ARISING IN ANY WAY
       OUT OF THE USE OF THIS SOFTWARE, EVEN IF ADVISED OF THE POSSIBILITY OF SUCH
       DAMAGE. */
    /* degree 5: 14 points (Hammer and Stroud's: a^2 19/30, b^2 19/33, weights 320/361 and 121/361) */
    {6, 0.79582242575422146, 0, 0, 0.88642659279778391},
    {8, 0.75878691063932813, 0.75878691063932813, 0.75878691063932813, 0.33518005540166207},
    /* degree 7: 34 points */
    {6, 0.98808616118867654, 0, 0, 0.20012989098356701},
    {8, 0.40795516735831938, 0.40795516735831938, 0.40795516735831938, 0.45715385606985276},
#if defined(MK_MUTATE) && MK_MUTATE == 920
    {8, 0.78110282100411854, 0.78110282100411854, 0.78110282100411854, 0.15379614006595868 * (1 + 1e-6)}, /* planted fault: a weight 1e-6 high */
#else
    {8, 0.78110282100411854, 0.78110282100411854, 0.78110282100411854, 0.15379614006595868},
#endif
    {12, 0.84805227568403874, 0.84805227568403874, 0, 0.15930172375100887},
    /* degree 9: 58 points */
    {6, 0.61368146959170899, 0, 0, 0.43327499574965456},
    {8, 0.87009978466197591, 0.87009978466197591, 0.87009978466197591, 0.050148795299349028},
    {8, 0.56411080702003003, 0.56411080702003003, 0.56411080702003003, 0.1988598381440235},
    {12, 0.87768712325767828, 0.87768712325767828, 0, 0.09178980613617764},
#if defined(MK_MUTATE) && MK_MUTATE == 921
    {25, 0.43226790263086218, 0.43226790263086218, 0.9385304218646, 0.096116803513373372}, /* planted fault: a coordinate to 13 digits */
#else
    {25, 0.43226790263086218, 0.43226790263086218, 0.93853042186467173, 0.096116803513373372},
#endif
    /* degree 11: 90 points */
    {6, 0.81261433409962647, 0, 0, 0.20247707361280018},
    {8, 0.60167526419826267, 0.60167526419826267, 0.60167526419826267, 0.11753834795645628},
    {8, 0.85545576101776, 0.85545576101776, 0.85545576101776, 0.044643912078829243},
    {8, 0.31339340451605474, 0.31339340451605474, 0.31339340451605474, 0.21599204525496912},
    {12, 0.73466828699700804, 0.73466828699700804, 0, 0.14519934586011571},
    {25, 0.45079993511450944, 0.45079993511450944, 0.96509966551271031, 0.061441994097835337},
    {25, 0.94124485721060325, 0.94124485721060325, 0.35390281459663014, 0.022614296138821884},
    /* degree 13 to 21: Diallo and Worku's rules as their data publishes them (data/published-results/cube),
       the values rounded to doubles, under its licence:

       MIT License

       Copyright (c) 2025 Moustapha Diallo

       Permission is hereby granted, free of charge, to any person obtaining a copy
       of this software and associated documentation files (the "Software"), to deal
       in the Software without restriction, including without limitation the rights
       to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
       copies of the Software, and to permit persons to whom the Software is
       furnished to do so, subject to the following conditions:

       The above copyright notice and this permission notice shall be included in all
       copies or substantial portions of the Software.

       THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
       IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
       FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
       AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
       LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
       OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
       SOFTWARE. */
    /* degree 13: 148 points */
    {6, 0.41808910296911261, 0, 0, 0.15063366553822996},
    {6, 0.99348898061389235, 0, 0, 0.028698606071616291},
    {8, 0.67141064619206547, 0.67141064619206547, 0.67141064619206547, 0.070829806763530609},
    {8, 0.89372539423507846, 0.89372539423507846, 0.89372539423507846, 0.020742403134045701},
    {24, 0.90212575093967917, 0.51568880711009191, 0, 0.073394508830556746},
    {25, 0.31253085867896996, 0.31253085867896996, 0.66534393179454865, 0.10982417038713276},
    {25, 0.8367587983561473, 0.8367587983561473, 0.30516670710045019, 0.043533455123935839},
    {25, 0.97066864750138926, 0.97066864750138926, 0.33744196399702647, 0.0084710944072979768},
    {25, 0.62304374476702051, 0.62304374476702051, 0.98874940925006716, 0.02275296671608968},
    /* degree 15: 199 points */
    {1, 0, 0, 0, 0.13147699975211127},
    {6, 0.92600778114016724, 0, 0, 0.051415757114627016},
    {8, 0.28864233100863879, 0.28864233100863879, 0.28864233100863879, 0.10222341371056019},
    {8, 0.59626208369471001, 0.59626208369471001, 0.59626208369471001, 0.057365074135731289},
    {8, 0.93666286101900198, 0.93666286101900198, 0.93666286101900198, 0.0058243239699342052},
    {12, 0.56751459161899609, 0.56751459161899609, 0, 0.096447131715274984},
    {12, 0.85040790360809848, 0.85040790360809848, 0, 0.030614098606926328},
    {24, 0.99613404784256387, 0.6093876618090921, 0, 0.019712794312128155},
    {25, 0.1760236248548325, 0.1760236248548325, 0.68396592480391027, 0.04331825379131915},
    {25, 0.78190646995369484, 0.78190646995369484, 0.35094515894177186, 0.0373728463967338},
    {25, 0.38890597312519964, 0.38890597312519964, 0.88500997776578905, 0.060686495907239416},
    {25, 0.72370790223039549, 0.72370790223039549, 0.95190774123273381, 0.023744813991789293},
    {25, 0.95474091838637121, 0.95474091838637121, 0.38636912226329534, 0.011497762232619576},
    /* degree 17: 282 points */
    {6, 0.35190500364788307, 0, 0, 0.079926098169626036},
    {6, 0.71008235285959687, 0, 0, 0.033445307885139768},
    {6, 0.93069554081648487, 0, 0, 0.044903349044561766},
    {8, 0.30952644294065429, 0.30952644294065429, 0.30952644294065429, 0.052687995638446568},
    {8, 0.57666907004245138, 0.57666907004245138, 0.57666907004245138, 0.060933352175182642},
    {8, 0.8487663753409882, 0.8487663753409882, 0.8487663753409882, 0.015228356594620587},
    {12, 0.50980213268035968, 0.50980213268035968, 0, 0.064355770283421918},
    {12, 0.90748215637150531, 0.90748215637150531, 0, 0.0068159344897934532},
    {24, 0.99698436144103175, 0.80159263191407049, 0, 0.0094340297342819807},
    {25, 0.27667333362899776, 0.27667333362899776, 0.71166605735320954, 0.055410661340626027},
    {25, 0.94023687492012731, 0.94023687492012731, 0.41765569646528411, 0.011136768436389865},
    {25, 0.79475738455728384, 0.79475738455728384, 0.43654102397071876, 0.030786919649279789},
    {25, 0.35299523230663471, 0.35299523230663471, 0.97285220611708856, 0.021506885495630096},
    {25, 0.97588591603147357, 0.97588591603147357, 0.80943877522479724, 0.0026289161673081138},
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
    {25, 0.70958720331120428, 0.70958720331120428, 0.24740153141946608, 0.039245554555260832},
    {25, 0.78573482213549084, 0.78573482213549084, 0.986903657078949, 0.0048930745035325393},
    {25, 0.79687173661143973, 0.79687173661143973, 0.56651389492392845, 0.01723717598633092},
    {25, 0.57358988690120416, 0.57358988690120416, 0.91562651357417968, 0.023049996222703126},
    {25, 0.91412912639814004, 0.91412912639814004, 0.37955553665922936, 0.0093287021601848354},
    {25, 0.96067690885370005, 0.96067690885370005, 0.62995097257762178, 0.0041927978412337596},
    {25, 0.31285934877386928, 0.31285934877386928, 0.98099757128023723, 0.012570754064612191},
    {48, 0.98470388343978266, 0.75237956861206301, 0.27987569993323042, 0.0084394996466182828},
    /* degree 21: 495 points */
    {1, 0, 0, 0, 0.043856282213383717},
    {6, 0.33735813181099433, 0, 0, 0.031582489386867862},
    {6, 0.9986154449990241, 0, 0, 0.0064163436433881116},
    {6, 0.76067171581954973, 0, 0, 0.039307009607200842},
    {8, 0.49506473626358194, 0.49506473626358194, 0.49506473626358194, 0.033077224255782404},
    {8, 0.72624342558796062, 0.72624342558796062, 0.72624342558796062, 0.013965556569570518},
    {8, 0.95281832254474297, 0.95281832254474297, 0.95281832254474297, 0.0018658391459820253},
    {8, 0.84669411775769032, 0.84669411775769032, 0.84669411775769032, 0.0096445222738730935},
    {12, 0.31686176229620117, 0.31686176229620117, 0, 0.032978233473302261},
    {12, 0.83621282590772872, 0.83621282590772872, 0, 0.012439528024398806},
    {12, 0.9488956654296985, 0.9488956654296985, 0, 0.0068953740746137207},
    {24, 0.74947664137079917, 0.42108439580189655, 0, 0.034943176217828047},
    {24, 0.97987428470248783, 0.52175303847400201, 0, 0.010217085439005522},
    {25, 0.23420001451608097, 0.23420001451608097, 0.54385269582299167, 0.042649232005248498},
    {25, 0.60695538854502817, 0.60695538854502817, 0.20109180330544435, 0.025621820740009096},
    {25, 0.42711348625306111, 0.42711348625306111, 0.82098063582010217, 0.024594490290535787},
    {25, 0.73253296116695155, 0.73253296116695155, 0.45521492876624015, 0.020237394010576185},
    {25, 0.22005723283715586, 0.22005723283715586, 0.92038378832991463, 0.02247844398398827},
    {25, 0.63490122972876706, 0.63490122972876706, 0.94348036157508886, 0.013216661050535566},
    {25, 0.98847235386553844, 0.98847235386553844, 0.42793194893577297, 0.0011408175714780907},
    {25, 0.80210160983412482, 0.80210160983412482, 0.99931493100274404, 0.0023541750602803588},
    {25, 0.89295511780155434, 0.89295511780155434, 0.5392026744031132, 0.01125405152429341},
    {25, 0.43491858243195303, 0.43491858243195303, 0.98254061166141027, 0.0071911173299945451},
    {25, 0.96092297442335095, 0.96092297442335095, 0.73224651545008868, 0.0025614175262346746},
    {48, 0.88521077270687487, 0.6729780984650644, 0.20383172475139402, 0.017291285733869899},
    {48, 0.98081150049416332, 0.81600244520665677, 0.29964023197904677, 0.0067313957480517727},
};
/* each rule: its degree, its point count, its first orbit and its number of orbits */
static const int mk_hexq_rules_[][4] = {{1, 1, 0, 1},     {3, 8, 1, 1},       {5, 14, 2, 2},       {7, 34, 4, 4},
                                         {9, 58, 8, 5},     {11, 90, 13, 7},    {13, 148, 20, 9},    {15, 199, 29, 13},
                                         {17, 282, 42, 16}, {19, 369, 58, 21}, {21, 495, 79, 26}};

/* an orbit's points, in the order of the 6 permutations of its generator and then the 8 sign patterns, each point
   once */
static inline int mk_hexq_orbit_(const double *o, double p[][3], double w[], int at)
{
    static const int perm[6][3] = {{0, 1, 2}, {0, 2, 1}, {1, 0, 2}, {1, 2, 0}, {2, 0, 1}, {2, 1, 0}};
    const double g[3] = {o[1], o[2], o[3]};
    int n = 0;
    for (int k = 0; k < 6; k++)
        for (int sg = 0; sg < 8; sg++) {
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
    int n = 0;
    for (int o = mk_hexq_rules_[r][2]; o < mk_hexq_rules_[r][2] + mk_hexq_rules_[r][3]; o++) n += mk_hexq_orbit_(mk_hexq_orb_[o], p, w, n);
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
