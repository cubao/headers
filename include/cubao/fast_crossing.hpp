// should sync
// - https://github.com/cubao/fast-crossing/blob/master/src/fast_crossing.hpp
// -
// https://github.com/cubao/headers/tree/main/include/cubao/fast_crossing.hpp

#ifndef CUBAO_FAST_CROSSING_HPP
#define CUBAO_FAST_CROSSING_HPP

#include <set>
#include <map>
#include <array>
#include <vector>
#include <optional>
#include <limits>
#include <cmath>

#include "flatbush.h"
#include "polyline_ruler.hpp"
#include "kd_quiver.hpp"
#include "point_in_polygon.hpp"

namespace cubao
{
constexpr double PI = 3.14159265358979323846;
using IntNx2 = Eigen::Matrix<int, Eigen::Dynamic, 2, Eigen::RowMajor>;

// https://github.com/isl-org/Open3D/blob/88693971ae7a7c3df27546ff7c5b1d91188e39cf/cpp/open3d/utility/Helper.h#L71
template <typename T> struct hash_eigen
{
    std::size_t operator()(T const &matrix) const
    {
        size_t hash_seed = 0;
        for (int i = 0; i < (int)matrix.size(); i++) {
            auto elem = *(matrix.data() + i);
            hash_seed ^= std::hash<typename T::Scalar>()(elem) + 0x9e3779b9 +
                         (hash_seed << 6) + (hash_seed >> 2);
        }
        return hash_seed;
    }
};

inline void sort_indexes(std::vector<Eigen::Vector2i> &indexes)
{
    std::sort(indexes.begin(), indexes.end(),
              [](const auto &idx1, const auto &idx2) {
                  if (idx1[0] == idx2[0]) {
                      return idx1[1] < idx2[1];
                  }
                  return idx1[0] < idx2[0];
              });
}

struct FastCrossing
{
    using FlatBush = flatbush::FlatBush<double>;
    using SegmentRanges = std::map<int, std::pair<int, int>>;
    struct ProjectedPoint
    {
        Eigen::Vector3d position;
        double distance;
        int polyline_index;
        int segment_index;
        double t;
    };
    using PolylineType = RowVectors;
    using LabelsType = FlatBush::LabelsType;
    using IntersectionType = std::tuple<
        // intersection point, intersection ratio: t, s
        Eigen::Vector2d, Eigen::Vector2d,
        // (poly idx, pt idx), (poly idx, pt idx)
        Eigen::Vector2i, Eigen::Vector2i //
        >;

    FastCrossing(bool is_wgs84 = false) : is_wgs84_(is_wgs84) {}

    int add_polyline(const PolylineType &polyline, int index = -1)
    {
        if (!polyline.rows()) {
            throw std::invalid_argument("empty polyline");
        }
        bush_.reset();
        return quiver(polyline(0, 0), polyline(0, 1)).add(polyline, index);
    }

    int add_polyline(const Eigen::Ref<const FlatBush::PolylineType> &polyline,
                     int index = -1)
    {
        if (!polyline.rows()) {
            throw std::invalid_argument("empty polyline");
        }
        bush_.reset();
        return quiver(polyline(0, 0), polyline(0, 1)).add(polyline, index);
    }

    void finish() const
    {
        if (bush_) {
            return;
        }
        if (!quiver_) {
            return;
        }
        auto &polylines = quiver_->polylines();
        size_t segments = 0;
        for (const auto &pair : polylines) {
            segments += std::max(0, pair.second.N() - 1);
        }
        if (segments > std::numeric_limits<int>::max()) {
            throw std::length_error("Too many segments for FlatBush");
        }
        bush_.emplace(static_cast<int>(segments));
        min_xy_scale_.setOnes();
        if (is_wgs84_) {
            min_xy_scale_.setConstant(std::numeric_limits<double>::infinity());
        }
        for (auto &pair : polylines) {
            const auto &ruler = pair.second;
            bush_->Add(ruler.polyline().leftCols<2>(), pair.first);
            if (is_wgs84_ && ruler.N() >= 2) {
                min_xy_scale_ =
                    min_xy_scale_.cwiseMin(ruler.k().head<2>().cwiseAbs());
            }
        }
        bush_->Finish();
    }
    std::vector<IntersectionType> intersections() const
    {
        auto &bush = this->bush();
        auto boxes = bush.boxes();
        std::set<std::array<int, 2>> pairs;
        for (int i = 0, N = boxes.rows(); i < N; ++i) {
            const auto &box = boxes.row(i);
            double x0 = box[0];
            double y0 = box[1];
            double x1 = box[2];
            double y1 = box[3];
            auto hits = bush.Search(std::min(x0, x1), std::min(y0, y1),
                                    std::max(x0, x1), std::max(y0, y1));
            for (auto &h : hits) {
                int j = h;
                if (i < j) {
                    pairs.insert({i, j});
                }
            }
        }
        if (pairs.empty()) {
            return {};
        }
        auto labels = bush.labels();
        std::vector<IntersectionType> ret;
        for (auto &pair : pairs) {
            const auto &label1 = labels.row(pair[0]);
            const auto &label2 = labels.row(pair[1]);
            if (label1[0] == label2[0] && label1[1] + 1 == label2[1]) {
                continue;
            }
            const auto &seg1 = boxes.row(pair[0]);
            const auto &seg2 = boxes.row(pair[1]);
            auto intersect =
                intersect_segments((Eigen::Vector2d)seg1.head(2), //
                                   (Eigen::Vector2d)seg1.tail(2), //
                                   (Eigen::Vector2d)seg2.head(2), //
                                   (Eigen::Vector2d)seg2.tail(2));
            if (intersect) {
                auto &xy_st = *intersect;
                ret.emplace_back(
                    std::get<0>(xy_st),
                    Eigen::Vector2d(std::get<1>(xy_st), std::get<2>(xy_st)),
                    label1, label2);
            }
        }
        return ret;
    }

    std::vector<IntersectionType> intersections(
        const std::tuple<double, double> &z_offset_range,
        // 2: no check, 1: only self intersection, 0: no self intersection
        int self_intersection = 2) const
    {
        double z_min = std::get<0>(z_offset_range);
        double z_max = std::get<1>(z_offset_range);
        if (std::isinf(z_max)) {
            z_max = std::numeric_limits<double>::max();
        }
        if (z_min > z_max || z_max < 0) {
            return {};
        }

        auto v = this->intersections();
        // filter by intersection
        if (self_intersection == 0) {
            v.erase(std::remove_if(v.begin(), v.end(),
                                   [](const auto &inter) {
                                       return std::get<2>(inter)[0] ==
                                              std::get<3>(inter)[0];
                                   }),
                    v.end());
        } else if (self_intersection == 1) {
            v.erase(std::remove_if(v.begin(), v.end(),
                                   [](const auto &inter) {
                                       return std::get<2>(inter)[0] !=
                                              std::get<3>(inter)[0];
                                   }),
                    v.end());
        }

        // filter by z
        if (z_min > 0 || z_max < std::numeric_limits<double>::max()) {
            v.erase(std::remove_if(v.begin(), v.end(),
                                   [&](auto &inter) { //
                                       auto p0 = this->coordinates(inter, true);
                                       auto p1 =
                                           this->coordinates(inter, false);
                                       double zz = std::fabs(p0[2] - p1[2]);
                                       return zz < z_min || zz > z_max;
                                   }),
                    v.end());
        }

        return v;
    }

    std::vector<IntersectionType> intersections(const Eigen::Vector2d &p0,
                                                const Eigen::Vector2d &p1,
                                                bool dedup = true) const
    {
        auto &bush = this->bush();
        double x0 = p0[0], y0 = p0[1];
        double x1 = p1[0], y1 = p1[1];
        auto hits = bush.Search(std::min(x0, x1), std::min(y0, y1),
                                std::max(x0, x1), std::max(y0, y1));
        if (hits.empty()) {
            return {};
        }
        std::vector<IntersectionType> ret;
        Eigen::Vector2i label1(0, 0);
        auto boxes = bush.boxes();
        auto labels = bush.labels();
        for (auto &idx : hits) {
            const auto &seg = boxes.row(idx);
            auto intersect = intersect_segments(p0, p1, //
                                                (Eigen::Vector2d)seg.head(2),
                                                (Eigen::Vector2d)seg.tail(2));
            if (!intersect) {
                continue;
            }
            const auto &label2 = labels.row(idx);
            auto &xy_ts = *intersect;
            ret.emplace_back(
                std::get<0>(xy_ts),
                Eigen::Vector2d(std::get<1>(xy_ts), std::get<2>(xy_ts)), //
                label1, label2);
        }
        std::sort(ret.begin(), ret.end(), [](const auto &t1, const auto &t2) {
            double tt1 = std::get<1>(t1)[0];
            double tt2 = std::get<1>(t2)[0];
            if (tt1 != tt2) {
                return tt1 < tt2;
            }
            return std::make_tuple(std::get<3>(t1)[0], std::get<3>(t1)[1]) <
                   std::make_tuple(std::get<3>(t2)[0], std::get<3>(t2)[1]);
        });
        if (dedup) {
            auto last = std::unique(
                ret.begin(), ret.end(), [](const auto &t1, const auto &t2) {
                    // xy, ts, (poly_idx, seg_idx), (poly_idx, seg_idx)
                    if (std::get<3>(t1)[0] != std::get<3>(t2)[0]) {
                        return false;
                    }
                    return (std::get<3>(t1)[1] == std::get<3>(t2)[1] &&
                            std::get<1>(t1)[1] == std::get<1>(t2)[1]) ||
                           ((std::get<3>(t1)[1] + 1) == std::get<3>(t2)[1] &&
                            std::get<1>(t1)[1] == 1.0 &&
                            std::get<1>(t2)[1] == 0.0) ||
                           ((std::get<3>(t1)[1] - 1) == std::get<3>(t2)[1] &&
                            std::get<1>(t1)[1] == 0.0 &&
                            std::get<1>(t2)[1] == 1.0);
                });
            ret.erase(last, ret.end());
        }
        return ret;
    }

    // xy, ts, label_of_cur_line, label_of_tree_line
    std::vector<IntersectionType> intersections(const PolylineType &polyline,
                                                bool dedup = true) const
    {
        std::vector<IntersectionType> ret;
        int N = polyline.rows();
        for (int i = 0; i < N - 1; ++i) {
            auto hit =
                intersections((Eigen::Vector2d)polyline.row(i).head(2),     //
                              (Eigen::Vector2d)polyline.row(i + 1).head(2), //
                              dedup);
            if (hit.empty()) {
                continue;
            }
            for (auto &h : hit) {
                auto &label_of_curr_seg = std::get<2>(h);
                label_of_curr_seg[1] = i;
            }
            bool has_dup = false;
            if (dedup && !ret.empty()) {
                // xy, ts, label1, label2
                auto &prev = ret.back();
                auto &curr = hit.front();
                auto &prev_label = std::get<3>(prev);
                auto &curr_label = std::get<3>(curr);
                if ((prev_label == curr_label &&
                     std::get<1>(prev)[1] == std::get<1>(curr)[1]) ||
                    (prev_label[0] == curr_label[0] &&
                     (prev_label[1] + 1) == curr_label[1] &&
                     std::get<1>(prev)[1] == 1.0 &&
                     std::get<1>(curr)[1] == 0.0) ||
                    (prev_label[0] == curr_label[0] &&
                     (prev_label[1] - 1) == curr_label[1] &&
                     std::get<1>(prev)[1] == 0.0 &&
                     std::get<1>(curr)[1] == 1.0)) {
                    has_dup = true;
                }
            }
            ret.insert(ret.end(), hit.begin() + (has_dup ? 1 : 0), hit.end());
        }
        return ret;
    }

    std::vector<IntersectionType>
    intersections(const Eigen::Ref<const FlatBush::PolylineType> &polyline,
                  bool dedup = true) const
    {
        PolylineType Nx3(polyline.rows(), 3);
        Nx3.leftCols<2>() = polyline;
        Nx3.col(2).setZero();
        return intersections(Nx3, dedup);
    }

    static Eigen::Vector3d coordinates(const RowVectors &xyzs, int seg_index,
                                       double t)
    {
        return xyzs.row(seg_index) * (1.0 - t) + xyzs.row(seg_index + 1) * t;
    }
    Eigen::Vector3d coordinates(int polyline_index, int seg_index,
                                double t) const
    {
        const PolylineRuler *ruler =
            quiver_ ? quiver_->polyline(polyline_index) : nullptr;
        if (!ruler) {
            throw std::out_of_range("[exception stub] map::at " +
                                    std::to_string(polyline_index));
        }
        return coordinates(ruler->polyline(), seg_index, t);
    }
    Eigen::Vector3d coordinates(const Eigen::Vector2i &index, double t) const
    {
        return coordinates(index[0], index[1], t);
    }
    Eigen::Vector3d coordinates(const IntersectionType &idx,
                                bool second = true) const
    {
        auto &ts = std::get<1>(idx);
        auto &idx1 = std::get<2>(idx);
        auto &idx2 = std::get<3>(idx);
        if (second) {
            return coordinates(idx2, ts[1]);
        }
        return coordinates(idx1, ts[0]);
    }

    std::pair<Eigen::Vector3d, Eigen::Vector3d> arrow(int polyline_index,
                                                      int point_index) const
    {
        auto polyline = quiver_->polyline(polyline_index);
        return {polyline->at(point_index), polyline->dir(point_index)};
    }

    std::vector<IntersectionType> intersections(const PolylineType &polyline,
                                                double z_min, double z_max,
                                                bool dedup = true) const
    {
        if (z_min > z_max) {
            return {};
        }
        auto ret = intersections(polyline, dedup);
        if (ret.empty()) {
            return {};
        }
        ret.erase(std::remove_if(
                      ret.begin(), ret.end(),
                      [&](auto &idx) {
                          auto &ts = std::get<1>(idx);
                          auto &idx1 = std::get<2>(idx);
                          auto &idx2 = std::get<3>(idx);
                          double z0 = coordinates(polyline, idx1[1], ts[0])[2];
                          double zz = coordinates(idx2[0], idx2[1], ts[1])[2];
                          return (zz < z0 + z_min) || (zz > z0 + z_max);
                      }),
                  ret.end());
        return ret;
    }

    std::vector<IntersectionType>
    intersections(const Eigen::Ref<const FlatBush::PolylineType> &polyline,
                  double z_min, double z_max, bool dedup = true) const
    {
        if (z_min > z_max) {
            return {};
        }
        return intersections(to_Nx3(polyline), z_min, z_max, dedup);
    }

    // segment index
    Eigen::Vector2i segment_index(int index) const
    {
        return bush_->label(index);
    }
    std::vector<Eigen::Vector2i>
    segment_index(const Eigen::VectorXi &indexes) const
    {
        const int N = indexes.size();
        std::vector<Eigen::Vector2i> ret;
        ret.reserve(N);
        for (int i = 0; i < N; ++i) {
            ret.push_back(segment_index(indexes[i]));
        }
        return ret;
    }
    // point index
    Eigen::Vector2i point_index(int index) const
    {
        return quiver_->index(index);
    }
    std::vector<Eigen::Vector2i>
    point_index(const Eigen::VectorXi &indexes) const
    {
        const int N = indexes.size();
        std::vector<Eigen::Vector2i> ret;
        ret.reserve(N);
        for (int i = 0; i < N; ++i) {
            ret.push_back(point_index(indexes[i]));
        }
        return ret;
    }
    int point_index(int polyline_index, int point_index) const
    {
        return quiver_->index(polyline_index, point_index);
    }

    std::vector<Eigen::Vector2i>
    within(const Eigen::Vector2d &min, const Eigen::Vector2d &max,
           bool segment_wise = true, // else point-wise
           bool sort = true) const
    {
        if (!quiver_) {
            return {};
        }
        auto hits = bush().Search(min[0], min[1], max[0], max[1]);
        if (hits.empty()) {
            return {};
        }
        std::vector<Eigen::Vector2i> ret;
        if (segment_wise) {
            ret = segment_index(Eigen::VectorXi::Map(&hits[0], hits.size()));
        } else {
            auto points = std::unordered_set<Eigen::Vector2i,
                                             hash_eigen<Eigen::Vector2i>>{};
            for (auto &idx : hits) {
                auto index = segment_index(idx);
                // first point of segment
                points.insert(index);
                index[1] += 1;
                // second point of segment
                points.insert(index);
            }
            for (auto &idx : points) {
                auto &xyzs = quiver_->polyline(idx[0])->polyline();
                double x = xyzs(idx[1], 0);
                if (x < min[0] || x > max[0]) {
                    continue;
                }
                double y = xyzs(idx[1], 1);
                if (y < min[1] || y > max[1]) {
                    continue;
                }
                ret.push_back(idx);
            }
        }
        if (sort) {
            sort_indexes(ret);
        }
        return ret;
    }
    std::vector<Eigen::Vector2i>
    within(const Eigen::Ref<const RowVectorsNx2> &polygon,
           bool segment_wise = true, //
           bool sort = true) const
    {
        Eigen::Vector2d min = polygon.colwise().minCoeff();
        Eigen::Vector2d max = polygon.colwise().maxCoeff();
        auto hits = bush().Search(min[0], min[1], max[0], max[1]);
        if (hits.empty()) {
            return {};
        }
        const int N = hits.size();
        std::vector<Eigen::Vector2i> segs;
        segs.reserve(N);
        RowVectorsNx2 P0(N, 2);
        RowVectorsNx2 P1(N, 2);
        {
            int i = -1;
            for (auto &idx : hits) {
                ++i;
                auto index = segment_index(idx);
                segs.push_back(index);
                auto &xyzs = quiver_->polyline(index[0])->polyline();
                P0.row(i) = xyzs.row(index[1]).head(2);
                P1.row(i) = xyzs.row(index[1] + 1).head(2);
            }
        }
        auto mask0 = point_in_polygon(P0, polygon);
        auto mask1 = point_in_polygon(P1, polygon);

        auto indexes =
            std::unordered_set<Eigen::Vector2i, hash_eigen<Eigen::Vector2i>>{};
        if (segment_wise) {
            // intersects polygon itself
            for (auto &xy_ts_label1_label2 : intersections(to_Nx3(polygon))) {
                indexes.insert(std::get<3>(xy_ts_label1_label2));
            }
            // one point of segment inside polygon: mask0 | mask1
            for (int i = 0; i < N; ++i) {
                if (mask0[i] || mask1[i]) {
                    indexes.insert(segs[i]);
                }
            }
        } else {
            for (int i = 0; i < N; ++i) {
                if (mask0[i]) {
                    indexes.insert(segs[i]);
                }
            }
            for (int i = 0; i < N; ++i) {
                if (mask1[i]) {
                    indexes.insert({segs[i][0], segs[i][1] + 1});
                }
            }
        }
        auto ret = std::vector<Eigen::Vector2i>(indexes.begin(), indexes.end());
        if (sort) {
            sort_indexes(ret);
        }
        return ret;
    }

    std::vector<Eigen::Vector2i> within(const Eigen::Vector2d &center,
                                        double width, double height,
                                        double heading = 0.0,
                                        bool segment_wise = true, //
                                        bool sort = true) const
    {
        double rad = (90.0 - heading) / 180.0 * PI;
        Eigen::Vector2d y(std::cos(rad), std::sin(rad));
        Eigen::Vector2d x(y[1], -y[0]);
        RowVectorsNx2 polygon(5, 2);
        polygon.row(0) = width / 2 * x - height / 2 * y;
        polygon.row(1) = width / 2 * x + height / 2 * y;
        polygon.row(2) = -width / 2 * x + height / 2 * y;
        polygon.row(3) = -width / 2 * x - height / 2 * y;
        polygon.row(4) = width / 2 * x - height / 2 * y;
        if (is_wgs84_) {
            polygon = enu2lla(to_Nx3(polygon),
                              Eigen::Vector3d(center[0], center[1], 0.0))
                          .leftCols(2);
        } else {
            polygon.col(0).array() += center[0];
            polygon.col(1).array() += center[1];
        }
        return within(polygon, segment_wise, sort);
    }

    // Inclusive segment-index envelope per polyline; may contain gaps.
    SegmentRanges within_segment_ranges(const Eigen::Vector2d &min,
                                        const Eigen::Vector2d &max) const
    {
        SegmentRanges ranges;
        for (const auto &label : within(min, max, true, false)) {
            int seg = label[1];
            auto [it, inserted] = ranges.try_emplace(label[0], seg, seg);
            if (!inserted) {
                it->second.first = std::min(it->second.first, seg);
                it->second.second = std::max(it->second.second, seg);
            }
        }
        return ranges;
    }

    // Closest eligible segment projection per polyline within a 3D radius.
    std::vector<ProjectedPoint>
    query(const Eigen::Vector3d &position, double radius,
          double max_z_offset = 0.0,
          std::optional<Eigen::Vector3d> direction = {},
          std::optional<double> max_angle_offset = {}) const
    {
        if (direction.has_value() != max_angle_offset.has_value()) {
            throw std::invalid_argument(
                "specify direction and max_angle_offset together");
        }
        Eigen::Vector3d unit_dir;
        double min_dot = 0.0;
        if (direction) {
            std::tie(unit_dir, min_dot) =
                PolylineRuler::direction_filter(*direction, *max_angle_offset);
        }
        std::map<int, ProjectedPoint> best;
        visit_projections(
            position, radius, direction ? &unit_dir : nullptr, min_dot,
            max_z_offset, [&](const ProjectedPoint &hit) {
                auto [it, inserted] = best.try_emplace(hit.polyline_index, hit);
                if (!inserted && closer_projection(hit, it->second)) {
                    it->second = hit;
                }
            });
        std::vector<ProjectedPoint> hits;
        hits.reserve(best.size());
        for (const auto &entry : best) {
            hits.push_back(entry.second);
        }
        std::sort(hits.begin(), hits.end(), closer_projection);
        return hits;
    }

    // Nearest point anywhere on a segment, not just at an indexed vertex.
    std::optional<ProjectedPoint>
    nearest_projection(const Eigen::Vector3d &position,
                       std::optional<double> radius = {}) const
    {
        double bound = radius.value_or(std::numeric_limits<double>::infinity());
        if (!radius && quiver_ && position.allFinite()) {
            // The KD tree only supplies a seed. Measure the upper bound in
            // the ruler's metric, not in the shared KD-tree ENU frame.
            auto indices = quiver_->nearest(position, 1).first;
            if (indices.size()) {
                auto label = point_index(indices[0]);
                const auto &ruler = *polyline_ruler(label[0]);
                if (ruler.N() >= 2) {
                    int seg = std::min(label[1], ruler.N() - 2);
                    bound = std::get<1>(ruler.nearest(position, seg, seg));
                }
            }
        }
        std::optional<ProjectedPoint> best;
        visit_projections(position, bound, nullptr, 0.0, 0.0,
                          [&](const ProjectedPoint &hit) {
                              if (!best || closer_projection(hit, *best)) {
                                  best = hit;
                              }
                          });
        return best;
    }

    // nearest (vertices)
    std::pair<Eigen::Vector2i, double>
    nearest(const Eigen::Vector3d &position, //
            bool return_squared_l2 = false) const
    {
        auto [idx, dist] = quiver_->nearest(position, return_squared_l2);
        return {point_index(idx), dist};
    }
    std::pair<Eigen::Vector2i, double>
    nearest(int index, //
            bool return_squared_l2 = false) const
    {
        auto [idx, dist] = quiver_->nearest(index, return_squared_l2);
        return {point_index(idx), dist};
    }
    std::pair<Eigen::Vector2i, double>
    nearest(const Eigen::Vector2i &index, //
            bool return_squared_l2 = false) const
    {
        return nearest(point_index(index[0], index[1]), return_squared_l2);
    }

    std::pair<IntNx2, Eigen::VectorXd> nearest(
        const Eigen::Vector3d &position, //
        std::optional<int> k = std::nullopt,
        std::optional<double> radius = std::nullopt,
        bool sort = true, //
        bool return_squared_l2 = false,
        std::optional<std::pair<Eigen::Vector3d, Quiver::FilterParams>> filter =
            std::nullopt) const
    {
        if (!k && !radius) {
            throw std::invalid_argument("should specify k or radius");
        }
        auto [ii, dd] =
            k ? quiver_->nearest(position, *k, sort, return_squared_l2)
              : quiver_->nearest(position, *radius, sort, return_squared_l2);
        if (filter) {
            auto [dir, params] = *filter;
            auto ii_dd = quiver_->filter(ii, dd, Arrow(position, dir), params);
            ii = ii_dd.first;
            dd = ii_dd.second;
        }
        IntNx2 labels(ii.size(), 2);
        for (Eigen::Index i = 0; i < ii.size(); ++i) {
            labels.row(i) = point_index(ii[i]).transpose();
        }
        return {std::move(labels), std::move(dd)};
    }

    bool is_wgs84() const { return is_wgs84_; }
    int num_poylines() const
    {
        return quiver_ ? quiver_->polylines().size() : 0;
    }
    const std::map<int, PolylineRuler> &polyline_rulers() const
    {
        static const std::map<int, PolylineRuler> dummy;
        if (!quiver_) {
            return dummy;
        }
        return quiver_->polylines();
    }
    const PolylineRuler *polyline_ruler(int label) const
    {
        if (!quiver_) {
            return nullptr;
        }
        return quiver_->polyline(label);
    }

    const FlatBush *export_bush(bool autobuild = true) const
    {
        if (autobuild) {
            finish();
        }
        return bush_ ? &*bush_ : nullptr;
    }
    const KdQuiver *export_quiver() const
    {
        return quiver_ ? &*quiver_ : nullptr;
    }

  private:
    const bool is_wgs84_{false};

    std::unique_ptr<KdQuiver> quiver_;
    KdQuiver &quiver(double lon, double lat)
    {
        if (!quiver_) {
            quiver_ =
                is_wgs84_
                    ? std::make_unique<KdQuiver>(Eigen::Vector3d(lon, lat, 0.0))
                    : std::make_unique<KdQuiver>();
        }
        return *quiver_;
    }

    static bool closer_projection(const ProjectedPoint &a,
                                  const ProjectedPoint &b)
    {
        return std::tie(a.distance, a.polyline_index, a.segment_index) <
               std::tie(b.distance, b.polyline_index, b.segment_index);
    }

    template <typename Visitor>
    void visit_projections(const Eigen::Vector3d &position, double radius,
                           const Eigen::Vector3d *unit_dir, double min_dot,
                           double max_z_offset, Visitor &&visit) const
    {
        if (!position.allFinite() || !(radius >= 0.0) ||
            !std::isfinite(max_z_offset)) {
            throw std::invalid_argument("expected a finite position/height "
                                        "limit and a nonnegative radius");
        }
        if (!quiver_) {
            return;
        }
        const auto &tree = bush();
        double inf = std::numeric_limits<double>::infinity();
        Eigen::Vector2d lo, hi;
        for (int axis = 0; axis < 2; ++axis) {
            // Use the smallest scale of all rulers, not the query latitude:
            // the bbox must cover all segments whose ruler distance <= radius.
            double scale = min_xy_scale_[axis];
            double span = scale > 0.0 && std::isfinite(radius)
                              ? std::nextafter(radius / scale, inf)
                              : inf;
            lo[axis] = std::nextafter(position[axis] - span, -inf);
            hi[axis] = std::nextafter(position[axis] + span, inf);
        }
        // Visit actual hits instead of scanning the min/max envelope, which
        // can span almost the entire polyline when it loops back near itself.
        for (int idx : tree.Search(lo[0], lo[1], hi[0], hi[1])) {
            auto label = tree.label(idx);
            int pid = label[0], seg = label[1];
            const auto &ruler = *polyline_ruler(pid);
            auto projection =
                ruler.nearest_impl(position, seg, seg, unit_dir, min_dot);
            if (!projection) {
                continue;
            }
            const auto &[point, distance, segment, t] = *projection;
            if (!std::isfinite(distance) || distance > radius ||
                (max_z_offset > 0.0 &&
                 std::abs(point[2] - position[2]) > max_z_offset)) {
                continue;
            }
            visit(ProjectedPoint{point, distance, pid, segment, t});
        }
    }

    mutable Eigen::Vector2d min_xy_scale_{1.0, 1.0};
    // auto rebuild flatbush
    mutable std::optional<FlatBush> bush_;
    const FlatBush &bush() const
    {
        finish();
        return *bush_;
    }
};
} // namespace cubao

#endif
