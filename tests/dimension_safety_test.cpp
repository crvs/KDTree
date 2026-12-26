#include "KDTree.hpp"

#include <algorithm>
#include <cmath>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <vector>

namespace {

double reference_dist2(point_t const& a, point_t const& b) {
    double sum = 0.0;
    for (size_t i = 0; i < a.size(); i++) {
        double const d = a.at(i) - b.at(i);
        sum += d * d;
    }
    return sum;
}

bool check_multidim_queries() {
    std::vector<size_t> const dims = {1, 2, 3, 4, 5, 7, 8, 9, 12, 16, 17};
    for (size_t const dim : dims) {
        pointVec points;
        for (size_t p = 0; p < 64; p++) {
            point_t pt(dim);
            for (size_t d = 0; d < dim; d++) {
                pt[d] = static_cast<double>((p * 17 + d * 31) % 97) / 10.0;
            }
            points.push_back(pt);
        }

        KDTree tree(points);
        point_t query(dim);
        for (size_t d = 0; d < dim; d++) {
            query[d] = static_cast<double>((d * 13 + 5) % 41) / 10.0;
        }

        // Brute-force nearest
        double best_d2 = std::numeric_limits<double>::infinity();
        size_t best_idx = 0;
        for (size_t p = 0; p < points.size(); p++) {
            double const d2 = reference_dist2(points[p], query);
            if (d2 < best_d2) {
                best_d2 = d2;
                best_idx = p;
            }
        }

        auto const got = tree.nearest_point(query);
        double const got_d2 = reference_dist2(got, query);
        if (std::fabs(got_d2 - best_d2) > 1e-12) {
            std::cerr << "nearest_point mismatch for dim=" << dim
                      << " got=" << got_d2 << " expected=" << best_d2
                      << " (idx " << best_idx << ")\n";
            return false;
        }

        // Brute-force neighborhood
        double const rad = 5.0;
        double const rad2 = rad * rad;
        size_t expected_nbh = 0;
        for (auto const& pt : points) {
            if (reference_dist2(pt, query) <= rad2) {
                expected_nbh++;
            }
        }
        auto const nbh = tree.neighborhood_indices(query, rad);
        if (nbh.size() != expected_nbh) {
            std::cerr << "neighborhood size mismatch for dim=" << dim
                      << " got=" << nbh.size() << " expected=" << expected_nbh
                      << "\n";
            return false;
        }
    }
    return true;
}

bool check_dimension_safety() {
    // Ragged construction must throw std::out_of_range via checked access.
    {
        pointVec const ragged = {
            {1, 2, 3},
            {4},
            {5, 6, 7},
            {8, 9, 10},
        };
        bool threw = false;
        try {
            KDTree tree(ragged);
            (void)tree;
        } catch (std::out_of_range const&) {
            threw = true;
        }
        if (!threw) {
            std::cerr << "Expected std::out_of_range on ragged construction\n";
            return false;
        }
    }

#ifdef NDEBUG
    // Shorter query against higher-dimensional tree (exercises dist2 guard).
    {
        pointVec const pts = {
            {1, 2, 3, 4, 5, 6, 7, 8},
            {2, 3, 4, 5, 6, 7, 8, 9},
            {3, 4, 5, 6, 7, 8, 9, 10},
        };
        KDTree tree(pts);
        point_t const short_q = {1.0, 2.0};

        bool threw_nearest = false;
        try {
            (void)tree.nearest_point(short_q);
        } catch (std::out_of_range const&) {
            threw_nearest = true;
        }

        bool threw_knn = false;
        try {
            (void)tree.nearest_points(short_q, 2);
        } catch (std::out_of_range const&) {
            threw_knn = true;
        }

        bool threw_nbh = false;
        try {
            (void)tree.neighborhood(short_q, 10.0);
        } catch (std::out_of_range const&) {
            threw_nbh = true;
        }

        if (!threw_nearest || !threw_knn || !threw_nbh) {
            std::cerr << "Expected std::out_of_range on shorter query\n";
            return false;
        }
    }

    // Longer query against lower-dimensional tree (exercises level bounds).
    {
        pointVec const pts = {
            {0, 0, 0}, {1, 0, 0}, {0, 1, 0}, {0, 0, 1}, {2, 0, 0}, {0, 2, 0},
            {0, 0, 2}, {1, 1, 1}, {2, 2, 2}, {3, 3, 3}, {4, 4, 4}, {5, 5, 5},
        };
        KDTree tree(pts);
        bool threw = false;
        try {
            (void)tree.neighborhood({0.5, 0.5, 0.5, 0.5}, 10.0);
        } catch (std::out_of_range const&) {
            threw = true;
        }
        if (!threw) {
            std::cerr << "Expected std::out_of_range on 4D neighborhood of 3D "
                         "tree\n";
            return false;
        }
    }

    // Two-point ragged tree (builds without comparing past level 0) queried.
    {
        pointVec const ragged2 = {{1}, {4, 5, 6}};
        KDTree tree(ragged2);
        bool threw_nbh = false;
        try {
            (void)tree.neighborhood({4, 5, 6}, 100.0);
        } catch (std::out_of_range const&) {
            threw_nbh = true;
        }
        bool threw_nn = false;
        try {
            (void)tree.nearest_point({1, 2, 3});
        } catch (std::out_of_range const&) {
            threw_nn = true;
        }
        if (!threw_nbh || !threw_nn) {
            std::cerr << "Expected std::out_of_range on ragged tree query\n";
            return false;
        }
    }
#endif

    return true;
}

} // namespace

int main() {
    if (!check_multidim_queries()) {
        return 1;
    }
    if (!check_dimension_safety()) {
        return 1;
    }
    return 0;
}
