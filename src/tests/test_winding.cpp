// Unit tests for Polyline::generalizedWindingNumber (Tusqh, Jacobson 2013).
// Build: part of the CMake project. Run: ./test_winding (or ctest).
#include "../Polyline.h"
#include <cmath>
#include <cstdio>
#include <iostream>
#include <sstream>
#include <random>
#include <vector>

using Clobscode::Point3D;
using Clobscode::Polyline;
using std::vector;

static int failures = 0;

static void check(bool ok, const char *what, double got, double expected)
{
    if (!ok) {
        ++failures;
        std::printf("FAIL %-55s got %.12f expected %.12f\n", what, got, expected);
    } else {
        std::printf("ok   %-55s %.6f\n", what, got);
    }
}

static void near(const char *what, double got, double expected, double tol = 1e-9)
{
    check(std::fabs(got - expected) <= tol, what, got, expected);
}

// Builds a Polyline, silencing the geometric warnings its constructor
// prints for the degenerate random soups of test 7.
static Polyline make(vector<Point3D> pts, vector<vector<unsigned int> > edges)
{
    std::ostringstream sink;
    std::streambuf *out = std::cout.rdbuf(sink.rdbuf());
    std::streambuf *err = std::cerr.rdbuf(sink.rdbuf());
    Polyline poly(pts, edges);
    std::cout.rdbuf(out);
    std::cerr.rdbuf(err);
    return poly;
}

static vector<Point3D> square(double x0, double y0, double x1, double y1)
{
    return {Point3D(x0, y0, 0), Point3D(x1, y0, 0), Point3D(x1, y1, 0), Point3D(x0, y1, 0)};
}

int main()
{
    const Point3D center(0.5, 0.5, 0), outside(2.0, 0.5, 0);

    // 1) Closed counter-clockwise square: 1 inside, 0 outside.
    Polyline ccw = make(square(0, 0, 1, 1), {{0, 1}, {1, 2}, {2, 3}, {3, 0}});
    near("closed CCW square, inside", ccw.generalizedWindingNumber(center), 1.0);
    near("closed CCW square, outside", ccw.generalizedWindingNumber(outside), 0.0);

    // 2) Clockwise square: -1 inside (orientation gives the sign).
    Polyline cw = make(square(0, 0, 1, 1), {{0, 3}, {3, 2}, {2, 1}, {1, 0}});
    near("closed CW square, inside", cw.generalizedWindingNumber(center), -1.0);

    // 3) Square with a missing side (dirty geometry): each remaining side
    //    subtends 90 degrees from the center, so w = 3/4.
    Polyline open3 = make(square(0, 0, 1, 1), {{0, 1}, {1, 2}, {2, 3}});
    near("square missing one side, center", open3.generalizedWindingNumber(center), 0.75);
    near("square missing one side, brute force", open3.generalizedWindingNumberBruteForce(center), 0.75);

    // 4) Square with a square hole (outer CCW, inner CW).
    vector<Point3D> ring = square(0, 0, 3, 3);
    vector<Point3D> hole = square(1, 1, 2, 2);
    ring.insert(ring.end(), hole.begin(), hole.end());
    Polyline holed = make(ring, {{0, 1}, {1, 2}, {2, 3}, {3, 0}, {4, 7}, {7, 6}, {6, 5}, {5, 4}});
    near("square with hole, point in the hole", holed.generalizedWindingNumber(Point3D(1.5, 1.5, 0)), 0.0);
    near("square with hole, point in the ring", holed.generalizedWindingNumber(Point3D(0.5, 1.5, 0)), 1.0);

    // 5) Overlapping duplicated loop: w = 2.
    vector<Point3D> dup = square(0, 0, 1, 1);
    vector<Point3D> dup2 = square(0, 0, 1, 1);
    dup.insert(dup.end(), dup2.begin(), dup2.end());
    Polyline twice = make(dup, {{0, 1}, {1, 2}, {2, 3}, {3, 0}, {4, 5}, {5, 6}, {6, 7}, {7, 4}});
    near("overlapping duplicated loop, inside", twice.generalizedWindingNumber(center), 2.0);

    // 6) Closed polygons: generalized == classic integer winding number.
    std::mt19937 rng(12345);
    std::uniform_real_distribution<double> U(-1.0, 1.0);
    {
        const unsigned int n = 40;
        vector<Point3D> star;
        vector<vector<unsigned int> > edges;
        for (unsigned int i = 0; i < n; ++i) {
            double a = 2 * M_PI * i / n, r = (i % 2) ? 0.4 : 1.0;
            star.push_back(Point3D(r * std::cos(a), r * std::sin(a), 0));
            edges.push_back({i, (i + 1) % n});
        }
        Polyline poly = make(star, edges);
        double worst = 0;
        for (int t = 0; t < 2000; ++t) {
            Point3D p(1.3 * U(rng), 1.3 * U(rng), 0);
            worst = std::max(worst, std::fabs(poly.generalizedWindingNumber(p) - poly.windingNumber(p)));
        }
        near("closed star: max |generalized - classic| (2000 pts)", worst, 0.0);
    }

    // 7) Random dirty edge soups (open chains, branches, shuffled and
    //    reversed edges): chain-based result == one-atan2-per-edge result.
    {
        double worst = 0;
        for (int trial = 0; trial < 200; ++trial) {
            unsigned int nv = 3 + rng() % 30;
            vector<Point3D> pts;
            for (unsigned int i = 0; i < nv; ++i) pts.push_back(Point3D(U(rng), U(rng), 0));
            vector<vector<unsigned int> > edges;
            unsigned int ne = 1 + rng() % (2 * nv);
            for (unsigned int e = 0; e < ne; ++e) {
                unsigned int a = rng() % nv, b = rng() % nv;
                if (a == b) b = (a + 1) % nv;
                if (e > 0 && rng() % 2) a = edges.back()[1]; // build some long chains
                if (a == b) b = (a + 1) % nv;
                edges.push_back({a, b});
            }
            Polyline poly = make(pts, edges);
            for (int t = 0; t < 50; ++t) {
                Point3D p(1.5 * U(rng), 1.5 * U(rng), 0);
                worst = std::max(worst, std::fabs(poly.generalizedWindingNumber(p) -
                                                  poly.generalizedWindingNumberBruteForce(p)));
            }
        }
        near("random edge soups: max |chains - brute force| (10000 pts)", worst, 0.0, 1e-9);
    }

    std::printf("\n%s (%d failure%s)\n", failures ? "FAILED" : "ALL PASSED", failures,
                failures == 1 ? "" : "s");
    return failures ? 1 : 0;
}
