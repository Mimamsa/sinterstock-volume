/** @file contours.h
 * @brief 料面水平等高線，不參與體積。 / Horizontal surface contours, independent of volume integration.
 */
#pragma once
#include "mesh_volume.h"
#include <algorithm>
#include <cmath>
#include <stdexcept>

struct ContourSegment {std::array<double,3> a,b;};
/** @brief 將料面三角形與每 0.1 m 的水平 Z 平面相交，輸出公尺座標線段。
 *         Intersect surface triangles with horizontal Z planes every 0.1 m, returning segments in meters.
 * @param triangles 已裁切場域與缺口的料面，不新增跨洞連線。 / Clipped surface; no new bridges over gaps.
 * @return 各段端點具有同一 Z；水平三角形及零長切點省略，線段不合併。
 *         Endpoints share Z; horizontal triangles and zero-length tangencies are omitted; segments remain unjoined.
 * @throws std::runtime_error 非有限／過大座標或超過兩百萬段時整體失敗，不回傳局部圖。
 *         Nonfinite/oversized coordinates or more than two million segments fail without returning partial contours.
 */
inline std::vector<ContourSegment> buildContours(const std::vector<MeshSurfaceTriangle> &triangles) {
    std::vector<ContourSegment> result;
    for(const auto &triangle:triangles) {
        const auto &v=triangle.vertices;
        for(const auto &p:v) for(double q:p) if(!std::isfinite(q)||std::abs(q)>1e6) throw std::runtime_error("Invalid contour coordinates");
        const double low=std::min({v[0][2],v[1][2],v[2][2]}),high=std::max({v[0][2],v[1][2],v[2][2]});
        // 半開邊避免同一頂點重算；完全水平三角形不產生任意網格邊。
        // Half-open edges avoid duplicate vertices; flat triangles do not emit arbitrary mesh edges.
        for(long long level=static_cast<long long>(std::ceil(low*10));level<static_cast<long long>(std::ceil(high*10));++level) {
            const double z=double(level)/10.;std::array<std::array<double,3>,2> hits{};int count=0;
            for(int edge=0;edge<3;++edge) {
                const auto &a=v[edge],&b=v[(edge+1)%3];
                if(!((a[2]<=z&&z<b[2])||(b[2]<=z&&z<a[2]))) continue;
                const double t=(z-a[2])/(b[2]-a[2]);
                if(count<2) hits[count++]={a[0]+t*(b[0]-a[0]),a[1]+t*(b[1]-a[1]),z};
            }
            if(count!=2||std::hypot(hits[0][0]-hits[1][0],hits[0][1]-hits[1][1])<1e-10) continue;
            if(result.size()>=2000000) throw std::runtime_error("Contour display exceeds 2,000,000 segments");
            result.push_back({hits[0],hits[1]});
        }
    }
    return result;
}
