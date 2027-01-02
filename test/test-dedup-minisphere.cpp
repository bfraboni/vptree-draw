#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <cstring>
#include <iostream>
#include <random>
#include <vector>

#include "geo.h"
#include "bvhsphere.h"
#include "vptree.h"
#include "draw.h"

namespace
{
    // Original recursive Welzl reference for bit-exact parity checks on bounded clouds.
    geo::Sphere minisphere_ref_rec(const std::vector<geo::Point>& points, int i, std::vector<geo::Point> r)
    {
        if (i == (int)points.size() || r.size() == 3)
        {
            if (r.size() == 0) return geo::Sphere(geo::Point::zero(), -1);
            if (r.size() == 1) return geo::Sphere(r[0], 0);
            if (r.size() == 2) return geo::Sphere(r[0], r[1]);
            return geo::Sphere(r[0], r[1], r[2]);
        }
        geo::Sphere s = minisphere_ref_rec(points, i + 1, r);
        if (!s.contains(points[i]))
        {
            r.push_back(points[i]);
            s = minisphere_ref_rec(points, i + 1, r);
        }
        return s;
    }

    geo::Sphere minisphere_ref(std::vector<geo::Point> points)
    {
        std::shuffle(points.begin(), points.end(), std::mt19937());
        return minisphere_ref_rec(points, 0, std::vector<geo::Point>());
    }

    bool same_bits(float a, float b)
    {
        return std::memcmp(&a, &b, sizeof(float)) == 0;
    }

    bool same_sphere(const geo::Sphere& a, const geo::Sphere& b)
    {
        return same_bits(a.pos.x, b.pos.x) && same_bits(a.pos.y, b.pos.y) && same_bits(a.r, b.r);
    }

    void check_containment(const std::vector<geo::Point>& pts, const geo::Sphere& s)
    {
        for (const auto& p : pts)
        {
            double d = std::hypot(double(p.x) - double(s.pos.x), double(p.y) - double(s.pos.y));
            assert(d <= double(s.r) + 1e-3);
        }
    }

    void test_minisphere_cases()
    {
        // Boundary sizes and degenerate shapes
        std::vector<std::vector<geo::Point>> clouds;
        clouds.push_back({ geo::Point(10.f, 20.f) });
        clouds.push_back({ geo::Point(0.f, 0.f), geo::Point(100.f, 0.f) });
        clouds.push_back({ geo::Point(0.f, 0.f), geo::Point(100.f, 0.f), geo::Point(50.f, 86.60254f) });
        clouds.push_back({ geo::Point(0.f, 0.f), geo::Point(100.f, 0.f), geo::Point(50.f, 5.f) });
        clouds.push_back({
            geo::Point(0, 0), geo::Point(10, 10), geo::Point(20, 20), geo::Point(30, 30),
            geo::Point(40, 40), geo::Point(50, 50)
        });
        clouds.push_back(std::vector<geo::Point>(12, geo::Point(42.5f, -17.25f)));

        std::mt19937 rng(42);
        std::uniform_real_distribution<float> dist(-500.f, 500.f);
        for (int n : { 10, 64, 250 })
        {
            std::vector<geo::Point> pts;
            pts.reserve(n);
            for (int i = 0; i < n; ++i)
                pts.emplace_back(dist(rng), dist(rng));
            clouds.push_back(pts);
        }

        for (const auto& cloud : clouds)
        {
            std::vector<geo::Point> c1 = cloud;
            geo::Sphere got = geo::minisphere(c1);
            geo::Sphere ref = minisphere_ref(cloud);
            assert(same_sphere(got, ref));
            check_containment(cloud, got);
        }

        // Empty cloud via 3-arg overload
        {
            std::vector<geo::Point> empty;
            geo::Sphere got = geo::minisphere(empty, 0, std::vector<geo::Point>());
            geo::Sphere ref = minisphere_ref_rec(empty, 0, std::vector<geo::Point>());
            assert(same_sphere(got, ref));
        }

        // 3-arg overload with pre-populated support sets of sizes 0, 1, 2, 3 and non-zero start index
        {
            std::vector<geo::Point> pts;
            for (int i = 0; i < 40; ++i)
                pts.emplace_back(dist(rng), dist(rng));

            std::vector<std::vector<geo::Point>> supports = {
                {},
                { geo::Point(-600.f, -600.f) },
                { geo::Point(-600.f, -600.f), geo::Point(600.f, 600.f) },
                { geo::Point(0.f, 0.f), geo::Point(100.f, 0.f), geo::Point(50.f, 80.f) }
            };
            for (const auto& r : supports)
            {
                for (int start : { 0, 15, (int)pts.size() })
                {
                    geo::Sphere got = geo::minisphere(pts, start, r);
                    geo::Sphere ref = minisphere_ref_rec(pts, start, r);
                    assert(same_sphere(got, ref));
                }
            }
        }

        // Large cloud to verify O(1) stack depth (no stack overflow)
        {
            std::vector<geo::Point> large;
            large.reserve(20000);
            for (int i = 0; i < 20000; ++i)
                large.emplace_back(dist(rng), dist(rng));
            geo::Sphere s = geo::minisphere(large);
            assert(s.r > 0.f);
            check_containment(large, s);
        }
    }

    void test_edge_dedup_cases()
    {
        svg::Layout layout(svg::Dimensions(1000, 1000), svg::Layout::BottomLeft);

        // Adjacent polygons sharing:
        // 1) a straight edge whose endpoints both have bulge == 0 (tests reverse edge ee with -0.0)
        // 2) an arc edge with non-zero bulge (tests reverse edge ee with negated bulge)
        cavc::Polyline<double> poly1;
        poly1.addVertex(10.0, 10.0, 0.0);
        poly1.addVertex(50.0, 10.0, 0.0);
        poly1.addVertex(50.0, 50.0, 0.5);
        poly1.addVertex(10.0, 50.0, 0.0);
        poly1.isClosed() = true;

        // Shares straight edge (10,10,0)->(50,10,0) in reverse: (50,10,0)->(10,10,0)
        cavc::Polyline<double> poly2;
        poly2.addVertex(50.0, 10.0, 0.0);
        poly2.addVertex(10.0, 10.0, 0.0);
        poly2.addVertex(10.0, -30.0, 0.0);
        poly2.addVertex(50.0, -30.0, 0.0);
        poly2.isClosed() = true;

        // Shares arc edge (50,50,0.5)->(10,50,0) in reverse: (10,50,0)->(50,50,-0.5)
        cavc::Polyline<double> poly3;
        poly3.addVertex(10.0, 50.0, 0.0);
        poly3.addVertex(50.0, 50.0, -0.5);
        poly3.addVertex(50.0, 90.0, 0.0);
        poly3.addVertex(10.0, 90.0, 0.0);
        poly3.isClosed() = true;

        std::vector<svg::CavcPoly::Edge> buf_lin;
        std::vector<svg::CavcPoly::Edge> buf_hash;
        svg::CavcPoly::EdgeSet edge_set;

        for (const auto& poly : { poly1, poly2, poly1, poly3 })
        {
            svg::CavcPoly cp_lin(poly, svg::Fill(), buf_lin, svg::Stroke(2, svg::Color(255, 255, 255)));
            svg::CavcPoly cp_hash(poly, svg::Fill(), buf_hash, edge_set, svg::Stroke(2, svg::Color(255, 255, 255)));
            std::string s_lin = cp_lin.toString(layout);
            std::string s_hash = cp_hash.toString(layout);
            assert(s_lin == s_hash);
            assert(buf_lin == buf_hash);
        }
        // poly1: 4 edges; poly2: 3 new (1 shared straight reversed); poly1 dup: 0; poly3: 3 new (1 shared arc reversed) => 10
        assert(buf_hash.size() == 10);

        // Explicitly verify -0.0 bulge in ee matches +0.0 bulge in e via EdgeHash
        {
            svg::CavcPoly::Edge e1 = { 10.0, 10.0, 0.0, 50.0, 10.0, 0.0 };
            svg::CavcPoly::Edge e2 = { 10.0, 10.0, -0.0, 50.0, 10.0, -0.0 };
            svg::CavcPoly::EdgeHash hasher;
            assert(hasher(e1) == hasher(e2));
        }

        // Verify resetEdgeBuffer clears both buffer and hash set
        {
            svg::CavcPoly cp_hash(poly1, svg::Fill(), buf_hash, edge_set, svg::Stroke(2, svg::Color(255, 255, 255)));
            cp_hash.resetEdgeBuffer();
            assert(buf_hash.empty());
            assert(edge_set.empty());
            std::string s_after = cp_hash.toString(layout);
            assert(buf_hash.size() == 4);
            assert(!s_after.empty());
        }

        // Verify vptree::draw respects pre-populated edgeBuffer
        {
            std::vector<geo::Point> pts;
            std::mt19937 rng(123);
            std::uniform_real_distribution<float> dist(100.f, 900.f);
            for (int i = 0; i < 24; ++i)
                pts.emplace_back(dist(rng), dist(rng));

            vptree::Tree tree(pts);
            cavc::Polyline<double> bounds;
            bounds.addVertex(1, 1, 0);
            bounds.addVertex(999, 1, 0);
            bounds.addVertex(999, 999, 0);
            bounds.addVertex(1, 999, 0);
            bounds.isClosed() = true;
            vptree::Cell cell;
            cell.shape.push_back(bounds);

            std::vector<svg::CavcPoly::Edge> buf;
            svg::Document doc1("unused1.svg", layout);
            vptree::draw(tree, 0, tree.root, cell, buf, doc1);
            std::size_t first_count = buf.size();
            assert(first_count > 0);

            // Second draw with the already-populated buffer must emit zero new edges
            svg::Document doc2("unused2.svg", layout);
            vptree::draw(tree, 0, tree.root, cell, buf, doc2);
            assert(buf.size() == first_count);
        }
    }
}

int main()
{
    test_minisphere_cases();
    test_edge_dedup_cases();
    std::cout << "PASS test-dedup-minisphere\n";
    return 0;
}
