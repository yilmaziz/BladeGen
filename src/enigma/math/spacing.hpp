// ENIGMAgrid — math.spacing
//
// One-dimensional stretching (clustering) functions.  Every function returns
// N values u[0..N-1] with u[0] = 0, u[N-1] = 1, strictly increasing.  The caller
// multiplies by the edge length L to get physical node positions.
//
// Source, opened (scanned report, NTRS 19800025680; equation numbers as printed there):
//   Vinokur, M., On One-Dimensional Stretching Functions for Finite-Difference Calculations,
//   NASA CR-3313 (October 1980).  Its t is u here, its xi is i/(N-1), its antisymmetric u is the
//   symmetric map w of vinokur(), and its slopes are the dimensionless s0 = dxi/dt(0), s1 = dxi/dt(1)
//   (eq. 27), i.e. L / ((N-1) s0) and L / ((N-1) s1) in the physical end slopes used here.
//     two-sided:  dxi/dt (32);  B = sqrt(s0 s1) (36), A = sqrt(s0/s1) (37), so in the physical slopes
//                 B = L / ((N-1) sqrt(s0 s1)) and A = sqrt(s1/s0);  t = u / (A + (1 - A) u) (44);
//                 B > 1: sinh(dy)/dy = B, u = 1/2 + tanh(dy (xi - 1/2)) / (2 tanh(dy/2)) (46)-(47);
//                 B < 1: sin(dx)/dx = B, u = 1/2 + tan(dx (xi - 1/2)) / (2 tan(dx/2)) (49)-(50).
//     one-sided:  s0 = sinh(2 dy)/(2 dy), t = 1 + tanh(dy (xi - 1)) / tanh(dy) (54)-(55), p. 15, "by
//                 scaling half of the above functions", i.e. of the anti-symmetric tanh function (47),
//                 which p. 10 calls "exactly the function derived by Roberts" (its ref. 8).  CR-3313
//                 does not use Roberts' beta: beta = coth(dy), as roberts() takes it, comes from the
//                 sources cited below as not opened.
//     inverse of y = sinh(x)/x:  the approximation (63)-(67), not used here (vinokur_delta() solves
//                 by bisection).  Next to B = 1 vinokur_delta() returns sqrt(6 |B - 1|), the leading
//                 factor of (63) and of (70) for sin(x)/x, without their correction 1 -+ 0.15 (y - 1) + ...
// Cited, NOT opened (nothing here is taken from them; CLAUDE.md rule 5):
//   Vinokur, M., J. Comput. Phys. 50 (1983) 215-234 (the journal version of CR-3313)
//   Roberts, G. O., Computational meshes for boundary layer problems, Proc. 2nd Int. Conf. Numerical
//     Methods in Fluid Dynamics, Springer (1971) 171-177, as CR-3313's ref. 8 gives it (the series,
//     Lecture Notes in Physics 8, as cited here before, is not checked)
//   Thompson, Warsi & Mastin, Numerical Grid Generation (1985)
// Root finder of the end-cell-exact Vinokur extension (ENG-003), not opened here:
//   Ridders, C. J. F., IEEE Trans. Circuits Syst. CAS-26 (1979) 979-980
//   Press, Teukolsky, Vetterling & Flannery, Numerical Recipes, 3rd ed. (2007), §9.2.1
//
// Conventions fixed for the whole project (docs/plan/synthesis_delta.md §11.2.3):
//   s0, s1 are PHYSICAL lengths, in the same unit as L: the first/last cell sizes, except under
//   SpacingMode::VinokurTanh (the published one-pass vinokur()), where they are the end SLOPES,
//   s0 = L u'(0) / (N-1) and s1 = L u'(1) / (N-1); its end cells only approach them as N grows.
//   Vinokur's B is the published one:  B = L / ((N-1) * sqrt(s0*s1)), evaluated as
//   L / ((N-1) * sqrt(s0) * sqrt(s1)) so that the product cannot underflow (ENG-028).
// Every real input must be finite: a non-finite one throws std::invalid_argument (ENG-214).
#pragma once

#include <vector>

namespace enigma::math {

enum class SpacingMode {
    Uniform,
    GeometricOneSide,   // clustered at u = 0, needs s0
    VinokurTanh,        // clustered at both ends, end SLOPES = s0, s1 (published one-pass form)
    RobertsSinh,        // clustered at u = 0, needs s0 (beta is solved for)
    VinokurExactCells,  // clustered at both ends, end CELLS = s0, s1 (extension, ENG-003)
};

struct SpacingRequest {
    int n = 0;            // number of nodes (>= 2)
    double length = 1.0;  // L, physical edge length (> 0)
    double s0 = 0.0;      // end size at u = 0: first cell (the end slope under VinokurTanh)
    double s1 = 0.0;      // end size at u = 1: last cell (the end slope under VinokurTanh)
    SpacingMode mode = SpacingMode::Uniform;
};

/// Dispatch on req.mode.  Throws std::invalid_argument on bad input, including a non-finite
/// length, s0 or s1 that the mode does not use.
std::vector<double> distribution(const SpacingRequest& req);

/// u[i] = i / (n-1).
std::vector<double> uniform(int n);

/// Geometric progression with first cell s0: cell[i+1] = r * cell[i], r > 1.
/// If s0 is not finer than the uniform cell L/(n-1) there is nothing to
/// cluster and the uniform distribution is returned; so it is for n = 2, whose one cell is L.
/// Throws std::invalid_argument for n < 2, a non-finite or non-positive L or s0, and an s0 so small
/// that the powers r^(n-1) of the ratio overflow (ENG-215): s0 below about L / DBL_MAX^((n-2)/(n-1)),
/// i.e. 8e-303 L at n = 51 and 7.5e-155 L at n = 3 (measured, L = 1, g++ 16.1 -O2).
std::vector<double> geometric_one_side(int n, double length, double s0);

/// Growth ratio r of the progression above (1.0 when it degenerates to uniform): the root of
/// (r^(n-1) - 1) / (r - 1) = L / s0, by bisection to adjacent doubles from r = 1 + eps.  Near r = 1
/// the first cell is met only to the resolution of r: a relative (n-2) eps / 2 when the root lies
/// above 1 + eps (1.1e-11 at n = 100001, s0 = (1 - 1e-10) L / (n-1)), and up to (n-2) eps when it
/// lies below, where 1 + 2 eps is returned (2.2e-11 at n = 100001, s0 = (1 - 1e-13) L / (n-1);
/// measured; ENG-232).  Same exceptions as geometric_one_side().
double geometric_ratio(int n, double length, double s0);

/// Vinokur two-sided stretching, the published one-pass form (CR-3313 eqs. 36-37, 44, 46-51).  The
/// end SLOPES of the mapping are matched to s0 and s1 exactly; the end CELLS therefore approach
/// s0 and s1 as n grows but are not equal to them (at n = 51, L = 1, s0 = 1e-3,
/// s1 = 2e-3 the first cell is 10 % too large; docs/study/01_stretching_functions.md).
/// For exact end cells use vinokur_exact_cells() below.
/// Throws std::invalid_argument on non-finite or non-positive input, and when the result would not
/// be strictly increasing in double precision; a folded grid is never returned (ENG-028).  This
/// happens for end slopes too small for the rounding of the map (about eps L; for example
/// s0 = s1 = 1e-20 L, or s0 = 1e-300 L with s1 = 1e-10 L or 1e-3 L, which gives non-finite nodes)
/// and for end slopes so large that the middle nodes collapse onto u = 1/2 (s0 = s1 above about
/// 1e13 L at n = 51; ENG-064).  For N >= 4 it also throws, from vinokur_delta(), where B is not finite
/// or above 2.53e305, i.e. sqrt(s0 s1) below L / ((N-1) 2.53e305) (ENG-217).  For N <= 3 the grid,
/// {0, 1} or {0, 1/(1+A), 1}, does not depend on B, and every finite positive input is accepted
/// (ENG-230).  B is formed so that it stays finite for slopes up to DBL_MAX (ENG-231).
std::vector<double> vinokur(int n, double length, double s0, double s1);

/// Solve sinh(d)/d = B (B > 1) or sin(d)/d = B (B < 1) for d > 0 (CR-3313 eqs. 46, 49); d = 0 at
/// B = 1, and the series d = sqrt(6 |B - 1|) for |B - 1| < 1e-6.  Throws std::invalid_argument for
/// a non-finite or non-positive B, and for B above DBL_MAX / asinh(DBL_MAX) = 2.53e305, whose root
/// lies beyond asinh(DBL_MAX) = 710.476, where sinh overflows (ENG-217).
double vinokur_delta(double B);

/// Result of vinokur_slopes_for_cells().
struct VinokurSlopes {
    double sigma0;    // end slope to request at u = 0 (physical, unit of L)
    double sigma1;    // end slope to request at u = 1
    int evaluations;  // calls of the one-pass vinokur() made by the solve
};

/// EXTENSION, not part of Vinokur (1980, 1983) (ENG-003, decision b).  The slopes
/// (sigma0, sigma1) for which the one-pass distribution u = vinokur(n, length,
/// sigma0, sigma1) has FINITE end cells equal to the request:
///     length * u[1] = s0,    length * (1 - u[n-2]) = s1.
/// The two conditions decouple: Vinokur's parameter A follows in closed form and B
/// from one strictly monotone scalar equation, solved by Ridders' method (derivation
/// in src/math/spacing.cpp).  In exact arithmetic a solution exists and is unique
/// exactly when
///     n >= 4,  0 < s0,  0 < s1,  s0 + s1 < length.
/// Only s0/L and s1/L matter (ENG-248): the solve runs in the unit L = 1, on d0 = s0/L and
/// d1 = s1/L as rounded, and multiplies its slopes by L at the end (derivation in spacing.cpp).
/// So u, the evaluation count and every exception of the solve are those of the request
/// (n, 1, d0, d1), bit for bit, once the input checks below are passed:
///   - scaling (L, s0, s1) by a power of two 2^k, even or odd k, changes nothing wherever the
///     scaled L, s0, s1 are themselves exact doubles, subnormal ones included (the Gate case
///     (n, 1, 1e-3, 2e-3) down to L = 2^-1014, below which 1e-3 L loses bits, and up to
///     L = 2^1023; measured), the input checks included;
///   - scaling by any other factor changes u only through the rounding of d0 and d1 (relative
///     eps/2 each; a request scaled in double reaches the solve within about 3 eps/2 of s0/L).
///     The input checks are made on the given L, s0, s1, so within an ulp of s0 + s1 = L they can
///     disagree with those of (n, 1, d0, d1) either way: (5, 0.01622420701310592,
///     0.005283245071514474, 0.010940961941591444) passes them and is met while d0 + d1 rounds
///     to 1; (9, 0.16046076961490091, 0.0081804959564753706, 0.15228027365842553) fails them while
///     (n, 1, d0, d1) passes and is met (ENG-263).
/// The end cells are exact to the rounding floor of the one-pass formula; both
/// relative end-cell errors, |u[1] - d0| / d0 and |1 - u[n-2] - d1| / d1, are verified against
///     tol = min(1e-12 + 64 eps L (1/sqrt(s0 s1) + 1/s1),  1e-6),   eps = 2.2e-16,
/// evaluated as min(1e-12 + 64 eps (1/sqrt(d0 d1) + 1/d1), 1e-6); the cells L u[1] and
/// L (1 - u[n-2]) carry in addition the rounding of d0, d1 and of the product by L
/// (tol = 1.8e-11 for L = 1, s0 = 1e-3, s1 = 2e-3; errors achieved are ~1e-13).  The
/// 1/s1 term is there because u near 1 is resolved only to eps.  The factor 64 and the 1e-12 are
/// chosen margins, not derived bounds (measured, not proved; ENG-067): 64 is a margin over the two
/// floor terms, where the tanh-branch error stays below 0.75 of eps L (1/sqrt(s0 s1) + 1/s1).  The
/// tan-branch pole term (below) reached 72 times that bracket at n = 1799; such requests (error
/// about 8e-14) are accepted through the absolute 1e-12, not through 64.  The 1e-12 also covers the
/// jump in the map (at most 3.1e-13) where vinokur_delta() switches to its small-delta series,
/// though the 64-term alone met every target placed inside it.
/// Requests that may be rejected although a solution exists:
///   - sqrt(s0 s1) or s1 below about 1e-10 L: the 1e-6 cap rejects them at the limit of double
///     precision instead of returning them with a large error;
///   - end cells more than ~1e3 times the uniform cell L/(n-1) (possible only with n >~ 2000): tol
///     leaves out one floor term, which on the tan branch near its pole grows to about
///     eps (n-1) omega (n = 54032, s0 = 0.138963 L, s1 = 0.298847 L: error 2.2e-12, tol 1.12e-12;
///     ENG-018);
///   - middle cells (L - s0 - s1)/(n - 3) below about max(50, n/2) eps L, next to s0 + s1 = L
///     (ENG-262, ENG-270).  There the member is near the pole of the tan branch (pi - delta from
///     about 2e-16 to 9e-7 in the measured cases, smaller for nearly equal end cells), and its
///     cells shrink towards the centre: the centre cell is about pi^2/(2(n-1)) of the mean middle
///     cell, a few ulps of u or less in this zone (4.9 ulp at the bound).  The one-pass map
///     evaluated in double is accurate to about 2 ulp of u per node there, enough to repeat nodes
///     at the centre: rejections were seen up to a centre cell of 3.3 ulp, none above 3.5 ulp (the
///     review, ENG-276).  One ulp of delta moves the end cells by up to about 1.4e-16 (n-1)
///     relative (1e-14 at n = 96, 7e-13 at n = 5001), below tol in the measured range, so these
///     rejections are not steps of delta.  This is a limit of the evaluation, not of the family
///     (ENG-273): at (1001, 0.07986698529857193, 0.06555270849790362,
///     0.014314276796645842), middle cells 227 eps L, the exact member, computed at 64-bit
///     precision, rounds to a strictly increasing grid (smallest cell 2.24 ulp of u) and is still
///     rejected (best candidate 8.7e-12 from the cells, tol 1.1e-12); at (96, 1,
///     0.7725184837057065, 0.22748151629414604), whose exact member repeats nodes when rounded,
///     members at the same A with omega lower by 1e-13 to 6e-13 meet tol and round to strictly
///     increasing grids (70-digit arithmetic, the review of ENG-273).  A pole-safe evaluation of
///     the map would shrink the zone; it is not done here (postponed until after Gate 0,
///     ENG-273).  Measured on 15000 requests (n = 101,
///     201, 401, 1001, 2001, 5001; middle cells 0.3..3e4 eps L; cells 0.05-0.95 L; any L): the
///     largest rejected middle cell was 16, 39, 79, 303, 533 and 1662 eps L, at most 0.33 (n-1)
///     eps L, larger for unequal end cells, and none at max(50, n/2) eps L or more; and on 30000
///     requests (n 4-201, middle cells 3e-17..1e-12 L): rejected 52 % of those with middle cells
///     below 1 eps L, 17 % at 1-10 eps L, 2.3 % at 10-100 eps L (the largest 22.7 eps L), none of
///     4919 at 100 eps L or more (main 0626825: 70 %, 20 %, 2.3 %, none; it also threw where the
///     walk reached its limit, or a probe with a repeated node ended it, with a candidate within
///     tol).
/// The returned slopes are L tau, tau the slopes in the unit L = 1, one rounding each: exact for a
/// power-of-two L while they are normal, and below DBL_MIN subnormal, with an absolute error of up
/// to 2^-1075 (ENG-248's request at L = 1e-300 gets sigma0 = 1.1e-315, 28 significant bits).
/// They are in the unit of L and must be doubles: near the pole of the tan branch they reach about
/// 1e14 L (n = 9, L = 1e300, s0 = 0.430014928779822 L, s1 = 0.5699850712201708 L needs 4.5e313 and
/// 7.9e313; ENG-231), and with few nodes they fall to about 1e-27 L (n = 4, s0 = 3.009e-10 L,
/// s1 = 1.871e-10 L needs 7.5e-28 L and 4.7e-28 L).  vinokur(n, length, sigma0, sigma1) forms its
/// A and B from these rounded slopes, so what it returns with them is checked: strictly
/// increasing, with both end-cell errors within tol (ENG-261).  At L = 1 that is the grid of
/// vinokur_exact_cells() itself.  Elsewhere it can miss: below DBL_MIN the slopes keep too few bits
/// (n = 4, s0 = 3.009e-10 L, s1 = 1.871e-10 L at L = 2^-984: both slopes round to 2^-1074 and the
/// end cells come out 12 % and 41 % off; ENG-248's request at 2^-997: 1.75e-9 against tol
/// 4.54e-10), next to s0 + s1 = L the map can repeat a node with slopes one ulp from those of
/// the unit (74 of the 22611 grids returned in the 30000-request sample above, all with middle
/// cells below 19 eps L and L != 1), and with a last cell below 1e-10 L one ulp of u near 1 can
/// take the end cell past tol with normal slopes ((4, 0.083034365642305222,
/// 1.3225038616209244e-07, 4.6940620599969586e-12): u meets the cells to 9.6e-7, vinokur() with
/// the slopes to 1.98e-6, against tol 1e-6).
/// Throws std::invalid_argument on invalid input and when tol is not met ("... not reachable by
/// the Vinokur family in double precision"), when a slope underflows to zero or overflows at this
/// L, and when vinokur() does not reproduce the cells with the slopes; vinokur_exact_cells()
/// returns u for such requests.  Each evaluation of the solve costs one O(n) call of vinokur(), and
/// the check one more (not counted in evaluations).
VinokurSlopes vinokur_slopes_for_cells(int n, double length, double s0, double s1);

/// EXTENSION (ENG-003): two-sided Vinokur stretching whose end CELLS are s0 and s1.
/// Equal, element for element, to vinokur(n, 1, tau0, tau1), with (tau0, tau1) the slopes the
/// solve finds in the unit L = 1: those vinokur_slopes_for_cells(n, 1, s0/L, s1/L) returns wherever
/// that request passes the input checks (above), and of which vinokur_slopes_for_cells(n, L, s0, s1)
/// returns L tau0 and L tau1 where they pass its check.  So it equals vinokur(n, length, sigma0,
/// sigma1) at L = 1, and at
/// L = 4^j while the slopes are normal and (n-1) sqrt(sigma0) sqrt(sigma1) is below DBL_MAX
/// (vinokur() then forms the same A and B; an odd power of two rounds the square roots
/// differently).  At any other L, vinokur(n, length, sigma0, sigma1) differs from it by the effect
/// of the rounded slopes on A and B, and vinokur_slopes_for_cells() returns the slopes only where
/// that grid meets the cells within tol (above).  Over 40000 random requests (L from 1e-300 to
/// 1e300, cells 4.5e-10..0.45 L, n 5-1003) the two grids were identical for 84 %, end cells
/// differed by at most 2.3e-7 relative (one ulp of u near 1 against a last cell of 4.9e-10 L),
/// nodes by at most 4.9e-13 while the slopes are normal and by up to 1.4e-10 where they are
/// subnormal (n = 5, L = 2e-299, slopes 1.1e-314 and 1.3e-315), and all 40000 slopes passed the
/// check (measured, g++ 16.1 -O2).  Same requirements and accuracy; it throws where the solve
/// throws, not where only the slopes fail.
std::vector<double> vinokur_exact_cells(int n, double length, double s0, double s1);

/// Roberts one-sided stretching for a given finite beta > 1 (beta -> 1+ is strong
/// clustering at u = 0, beta -> infinity is uniform): CR-3313 eq. (55), written in dy alone there,
/// with beta as the not-opened sources use it, dy = artanh(1/beta):
///     u = 1 + tanh(dy (xi - 1)) / tanh(dy),   xi = i/(n-1),
/// whose end slope is dxi/du(0) = sinh(2 dy)/(2 dy) (eq. 54).  With beta = coth(dy) the right side is
/// the quotient ((beta + 1) - (beta - 1) K^(1 - xi)) / (K^(1 - xi) + 1), K = (beta + 1)/(beta - 1) =
/// e^(2 dy), and, by tanh(dy) - tanh(a) = sinh(dy - a) / (cosh(dy) cosh(a)) with a = dy (1 - xi),
///     u = sinh(dy xi) / (sinh(dy) cosh(dy (1 - xi))),
/// the form evaluated here, a product of positive factors that does not cancel for any beta, with
/// dy = log1p(2 / (beta - 1)) / 2.  (The quotient form, evaluated here before fix/ENG-120, lost
/// accuracy in proportion to beta and folded from beta = 1e15.)  Above beta = 1 / ((n-1) DBL_MIN),
/// about 4.5e307 / (n-1), dy xi becomes subnormal at the first nodes, which lose relative precision
/// (relative errors at beta = 1e307: 6.9e-16 at n = 51, 3.3e-15 at n = 1001, 1.5e-12 at n = 100001;
/// at beta = DBL_MAX: 2.1e-14, 3.3e-13, 3.8e-11; absolute error at most 4.4e-16; measured, g++ 16.1
/// -O2, ENG-233).  Accuracy: tests/test_spacing.cpp.
std::vector<double> roberts(int n, double beta);

/// The beta for which the first Roberts cell L * roberts(n, beta)[1] is s0: bisection on
/// ln(beta - 1) from beta = 1 + eps to 1 + e^34, to adjacent doubles.  Requires 0 < s0 < L/(n-1).
/// beta is a double, so the first cell is met only to the resolution of beta, about
/// ulp(beta) / (beta - 1) relative as beta -> 1: at n = 51 the first cells of adjacent betas differ
/// by 1.6e-4 at s0 = 1e-12 L (beta - 1 = 1.3e-12) and by 24 % at s0 = 1e-15 L (measured).  Within a
/// few ulp of L/(n-1) it is met to rounding.  Throws std::invalid_argument for n < 3, a non-finite or
/// non-positive L or s0, s0 not finer than L/(n-1), and s0 finer than the first cell at
/// beta = 1 + eps (2.4e-16 L at n = 51), which no beta reaches (ENG-216).
double roberts_beta_for_first_cell(int n, double length, double s0);

}  // namespace enigma::math
