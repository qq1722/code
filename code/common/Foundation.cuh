
#ifndef __SPH_COMMON_CUH__
#define __SPH_COMMON_CUH__

#include <corecrt_math_defines.h>
#include <cmath>
#include <common/UtilMath.h>
#include <EigenUtil.h>
#include <common/Particle2D.h>
#include <common/BackgroundGrid.h>
namespace sk
{
      inline int2 calc_bgrid_pos(float2& p, double bg_cell_size)
    {
        int2 grid_pos;
        grid_pos.x = floor((p.x) / bg_cell_size);
        grid_pos.y = floor((p.y) / bg_cell_size);
        return grid_pos;
    }

      inline uint calc_bgrid_hash(int2& grid_pos, uint2& bg_grid_size)
    {
        if (grid_pos.x < 0 || grid_pos.x >= bg_grid_size.x || grid_pos.y < 0 || grid_pos.y >= bg_grid_size.y)
            return (uint)0xffffffff;

        return ((uint)(grid_pos.y)) * bg_grid_size.x + (uint)(grid_pos.x);
    }

      inline int2 calc_grid_pos(const float2 p, const double cell_size)
    {
        int2 grid_pos;
        grid_pos.x = floor((p.x) / cell_size);
        grid_pos.y = floor((p.y) / cell_size);
        return grid_pos;
    }

      inline uint calc_grid_hash(const int2 grid_pos, const uint2 grid_size)
    {
        if (grid_pos.x < 0 || grid_pos.x >= grid_size.x || grid_pos.y < 0 || grid_pos.y >= grid_size.y)
            return (uint)0xffffffff;

        return ((uint)(grid_pos.y)) * grid_size.x + (uint)(grid_pos.x);
    }

      inline uint calc_bgrid_hashvalue(float2& p, uint2& bg_grid_size, double bg_cell_size)
    {
        int2 grid_pos;
        grid_pos.x = floor((p.x) / bg_cell_size);
        grid_pos.y = floor((p.y) / bg_cell_size);

        if (grid_pos.x < 0 || grid_pos.x >= bg_grid_size.x || grid_pos.y < 0 || grid_pos.y >= bg_grid_size.y)
        {
            return (uint)0xffffffff;
        }
        return ((uint)(grid_pos.y)) * bg_grid_size.x + (uint)(grid_pos.x);
    }

      inline void calc_projected_velocity(float2& v1, float2& v2)
    {
        // 示例：粒子速度和边界法向量
        double vx = v1.x, vy = v1.y;  // 粒子速度 (vx, vy)
        double nx = v2.x, ny = v2.y;  // 边界法向量 (nx, ny)，假设边界在 y = 0

        // 计算速度在法线方向的分量 v_normal
        double v_normal = vx * nx + vy * ny;

        // 计算法向速度分量
        double v_normal_x = v_normal * nx;
        double v_normal_y = v_normal * ny;

        // 计算切向速度分量 (沿边界的分量)
        double v_tangent_x = vx - v_normal_x;
        double v_tangent_y = vy - v_normal_y;

        v1.x = v_tangent_x;
        v1.y = v_tangent_y;
        //// 反向法向速度 (速度对称反射)
        //v1.x = v_tangent_x - v_normal_x;
        //v1.y = v_tangent_y - v_normal_y;
    };

      inline void calc_sym_velocity(float2& v1, float2& v2)
    {
        // 示例：粒子速度和边界法向量
        double vx = v1.x, vy = v1.y;  // 粒子速度 (vx, vy)
        double nx = v2.x, ny = v2.y;  // 边界法向量 (nx, ny)，假设边界在 y = 0

        // 计算速度在法线方向的分量 v_normal
        double v_normal = vx * nx + vy * ny;

        // 计算法向速度分量
        double v_normal_x = v_normal * nx;
        double v_normal_y = v_normal * ny;


        v1.x = -v_normal_x;
        v1.y = -v_normal_y;
        //// 计算切向速度分量 (沿边界的分量)
        //double v_tangent_x = vx - v_normal_x;
        //double v_tangent_y = vy - v_normal_y;

        //// 反向法向速度 (速度对称反射)
        //v1.x = v_tangent_x - v_normal_x;
        //v1.y = v_tangent_y - v_normal_y;
    };

    //插值局部距离
      inline double interpolate_dis_adaptive(float2 pos, int2 p0, BGrid2D* dBgrid, uint2 bg_grid_size, double bg_cell_size)
    {
        int2 p1 = make_int2(p0.x + 1, p0.y);
        int2 p2 = make_int2(p0.x, p0.y + 1);
        int2 p3 = make_int2(p0.x + 1, p0.y + 1);

        uint bgrid_hash_0 = calc_bgrid_hash(p0, bg_grid_size);
        double Q11 = dBgrid[bgrid_hash_0].dis;

        uint bgrid_hash_1 = calc_bgrid_hash(p1, bg_grid_size);
        double Q21 = dBgrid[bgrid_hash_1].dis;

        uint bgrid_hash_2 = calc_bgrid_hash(p2, bg_grid_size);
        double Q12 = dBgrid[bgrid_hash_2].dis;

        uint bgrid_hash_3 = calc_bgrid_hash(p3, bg_grid_size);
        double Q22 = dBgrid[bgrid_hash_3].dis;

        double x = double(pos.x);
        double y = double(pos.y);

        double x1 = double(p0.x) * bg_cell_size;
        double y1 = double(p0.y) * bg_cell_size;

        double x2 = double(p3.x) * bg_cell_size;
        double y2 = double(p3.y) * bg_cell_size;

        double denom = (x2 - x1) * (y2 - y1);

        // 插值计算
        double result =
            (Q11 * (x2 - x) * (y2 - y) +
                Q21 * (x - x1) * (y2 - y) +
                Q12 * (x2 - x) * (y - y1) +
                Q22 * (x - x1) * (y - y1)) / denom;

        return result;
    }

    

    // 计算点到线段 (AB) 的最近点
      inline float2 closestPointOnSegment(const float2& p, float2& a, float2& b)
    {
        float2 ab{ b.x - a.x, b.y - a.y }; // 向量 AB
        float2 ap{ p.x - a.x, p.y - a.y }; // 向量 AP

        double abLengthSquared = ab.x * ab.x + ab.y * ab.y; // AB长度的平方

        // 若 AB 的长度为0，返回A点
        if (abLengthSquared == 0.0) return a;

        // 投影参数 t，表示投影在AB上的比例
        double t = (ap.x * ab.x + ap.y * ab.y) / abLengthSquared;

        // 限制 t 在 [0, 1] 范围内，确保最近点在线段上
        t = fmaxf(0.0, fminf(1.0, t));

        // 计算最近点坐标
        return float2{ float(a.x + t * ab.x), float(a.y + t * ab.y) };
    }

    // 计算两点之间的欧几里得距离的平方
      inline double distance2(const float2& a, const float2& b)
    {
        return (a.x - b.x) * (a.x - b.x) + (a.y - b.y) * (a.y - b.y);
    }

    //计算两点之间的欧几里得距离
      inline double distance(const float2& a, const float2& b)
    {
        return sqrtf(distance2(a, b));
    }

    //计算点到多边形的最近点
    void closest_point_to_polygon(std::vector<cvector2d>& input, const std::vector<cvector2d>& polygon);

    // 计算点到多边形的最近点
      inline float2 closest_point_to_polygon(const float2& p, const float2* polygon, uint num_polygon)
    {
        double minDistance = 1e10f;
        float2 closestPoint;

        // 遍历多边形的每条边
        for (uint i = 0; i < num_polygon; ++i) {
            float2 apos = polygon[i];
            float2 bpos = polygon[(i + 1) % num_polygon]; // 下一个顶点，闭合多边形

            float2 candidate = closestPointOnSegment(p, apos, bpos);
            double d = distance2(p, candidate);

            // 更新最近点
            if (d < minDistance) {
                minDistance = d;
                closestPoint = candidate;
            }
        }
        return closestPoint;
    }

    // 计算点到多边形的最近点
      inline uint closest_edge_to_polygon(const float2& p, const float2* polygon, uint num_polygon)
    {
        uint eid = 0;
        double minDistance = 1e10f;

        // 遍历多边形的每条边
        for (uint i = 0; i < num_polygon; ++i) {
            float2 apos = polygon[i];
            float2 bpos = polygon[(i + 1) % num_polygon]; // 下一个顶点，闭合多边形

            float2 candidate = closestPointOnSegment(p, apos, bpos);
            double d = distance2(p, candidate);

            // 更新最近点
            if (d < minDistance) {
                minDistance = d;
                eid = i;
            }
        }
        //float2 closest_edge_dir = polygon[eid] - polygon[(eid + 1) % num_polygon];
        return eid;
    }

    // 计算点到多边形的最近距离
       inline double closest_dis_to_polygon(const float2& p, const float2* polygon, unsigned int num_polygon) {

        double minDistance = 1e10f;

        // 遍历多边形的每条边
        for (unsigned i = 0; i < num_polygon; ++i) {
            float2 apos = polygon[i];
            float2 bpos = polygon[(i + 1) % num_polygon]; // 下一个顶点，闭合多边形

            float2 candidate = closestPointOnSegment(p, apos, bpos);
            double d = distance2(p, candidate);

            // 更新最近点
            if (d < minDistance) {
                minDistance = d;
            }
        }
        return sqrtf(minDistance);
    }

    // 顺时针旋转90°，得到垂直向量
      inline float2 perpendicular(const float2& v) {
        return { v.y, -v.x };
    }

    // 叉积 (B - A) × (P - A)
      inline double cross(const float2& A, const float2& B, const float2& P) {
        //当使用单精度浮点数时，存在浮点数误差
        double val = (B.x - A.x) * (P.y - A.y) - (P.x - A.x) * (B.y - A.y);
        if (std::fabs(val) < double(1e-9))
        {
            val = 0.0f;
        }
        return val;
    }

    // 判断点是否在四边形内部（假设四边形是凸的）
    // 四个点按顺时针或逆时针顺序排列
      inline bool is_point_in_quad(const float2& P, const float2* square) {

        double c1 = cross(square[0], square[1], P);
        double c2 = cross(square[1], square[2], P);
        double c3 = cross(square[2], square[3], P);
        double c4 = cross(square[3], square[0], P);

        bool all_positive = (c1 > 0 && c2 > 0 && c3 > 0 && c4 > 0);
        bool all_negative = (c1 < 0 && c2 < 0 && c3 < 0 && c4 < 0);

        return all_positive || all_negative;
    }

      inline bool is_point_in_square(float2 p0, double h, float2 dir, float2 p1)
    {
        float2 u = normalize(dir);         // 主方向
        float2 v = perpendicular(u);       // 垂直方向

        float2 offset1 = u * h;
        float2 offset2 = v * h;

        // 计算四边形四个点（顺时针）
        float2 quad[4];
        quad[0] = p0 - offset1 + offset2;
        quad[1] = p0 + offset1 + offset2;
        quad[2] = p0 + offset1 - offset2;
        quad[3] = p0 - offset1 - offset2;
      
        return is_point_in_quad(p1, quad);
    }

      inline void compute_square(float2 p0, double h, float2 dir, float2* quad)
    {
        double norm = std::sqrt(dir.x * dir.x + dir.y * dir.y);
        if (norm < 0.000001f)
        {
            dir = { 1.0f, 0.0f };
        }
       
        float2 u = normalize(dir);         // 主方向
        float2 v = perpendicular(u);       // 垂直方向

        float2 offset1 = u * h;
        float2 offset2 = v * h;

        // 计算四边形四个点（顺时针）
        quad[0] = p0 - offset1 + offset2;
        quad[1] = p0 + offset1 + offset2;
        quad[2] = p0 + offset1 - offset2;
        quad[3] = p0 - offset1 - offset2;
    }

    // 射线与线段求交
      inline double cross1(const float2& p0,const float2& other)
         { return p0.x * other.y - p0.y * other.x; }

      inline bool getRaySegmentIntersection(
        const float2& rayOrigin, const float2& rayDir,
        const float2& segA, const float2& segB,
        float2& intersection)
    {
        float2 v1 = rayOrigin - segA;
        float2 v2 = segB - segA;
        float2 v3 = { -rayDir.y, rayDir.x }; // 垂直于 rayDir 的向量

        double dot = v2.x * v3.x + v2.y * v3.y;
        if (std::fabs(dot) < 1e-8) return false; // 平行无交点
        double t1 = cross1(v2,v1) / dot;
        double t2 = (v1.x*v3.x + v1.y*v3.y) / dot;

        if (t1 >= 0 && t2 >= 0 && t2 <= 1) {
            intersection = rayOrigin + rayDir * t1;
            return true;
        }
        return false;
    }
    //计算四边形内的光滑步长
      inline double compute_quad_length(float2 p0, double h, float2 dir, float2 p1)
    {
        return 1.0f;
        double norm = std::sqrt(dir.x * dir.x + dir.y * dir.y);
        if (norm < 0.000001f)
        {
            dir = { 1.0f, 0.0f };
        }

        float2 u = normalize(dir);         // 主方向
        float2 v = perpendicular(u);       // 垂直方向

        float2 offset1 = u * h;
        float2 offset2 = v * h;

        // 计算四边形四个点（顺时针）
        float2 quad[4];
        quad[0] = p0 - offset1 + offset2;
        quad[1] = p0 + offset1 + offset2;
        quad[2] = p0 + offset1 - offset2;
        quad[3] = p0 - offset1 - offset2;

        float2 center = p0;
        float2 direction = p1 - center;

        float2 closestPoint;
        double minDist = std::numeric_limits<double>::max();
        bool found = false;

        for (size_t i = 0; i < 4; ++i) {
            float2 a = quad[i];
            float2 b = quad[(i + 1) % 4];
            float2 intersection;

            if (getRaySegmentIntersection(center, direction, a, b, intersection)) {
                double dist = length(intersection - center);
                if (dist < minDist) {
                    minDist = dist;
                    closestPoint = intersection;
                    found = true;
                }
            }
        }

        double rate = h / minDist;

        return rate;
    }

      inline float2 vector_bilinear_interpolate(const float2& va, const float2& vb, const float2& vc, const float2& vd,
        double s, double t) {
        float2 result;
        result.x = va.x * (1 - s) * (1 - t) + vb.x * s * (1 - t) + vc.x * s * t + vd.x * (1 - s) * t;
        result.y = va.y * (1 - s) * (1 - t) + vb.y * s * (1 - t) + vc.y * s * t + vd.y * (1 - s) * t;
        return result;
    }

      inline double comp_time_step(const double& cfl, const double& max_vel, const double& h)
    {
        if (max_vel < 0.000001f)
        {
            return 0.0001f;
        }
        if (max_vel > 0.0f)
        {
            return cfl * h / max_vel;
        }
        else
        {
            return 0.001f;
        }
    }

    // 计算点相对于线段的对称点
    inline void calculateSymmetricPoint(
        float2& p0,      // 点 (x0, y0)
        float2& p1,      // 线段端点1 (x1, y1)
        float2& p2,       // 线段端点2 (x2, y2)
        uint& index,      // 点的索引
        Particle2D* dMem_sym)
    {
        // 计算直线 AB 的方向向量
        double dx = p2.x - p1.x;
        double dy = p2.y - p1.y;

        // 计算点 P 到直线的垂足的参数 t
        double t = ((p0.x - p1.x) * dx + (p0.y - p1.y) * dy) / (dx * dx + dy * dy);

        // 计算垂足 P'(x1', y1')
        double x1_prime = p1.x + t * dx;
        double y1_prime = p1.y + t * dy;

        // 计算对称点 P'(x0', y0')
        double x0_prime = 2 * x1_prime - p0.x;
        double y0_prime = 2 * y1_prime - p0.y;

        float2 sym_pos = make_float2(x0_prime, y0_prime);
        dMem_sym[index].pos = sym_pos;
    }

    //点到向量的最近距离
      inline double projectPointOnVector(float2 p, float2 a, float2 b) {
        double abX = b.x - a.x;
        double abY = b.y - a.y;
        double apX = p.x - a.x;
        double apY = p.y - a.y;

        double abLenSquared = abX * abX + abY * abY; // Length of vector AB squared
        if (abLenSquared == 0)
        {
            double dis = length(p - a);
            return dis; // AB is a point, so the projection is A itself
        }

        double t = (apX * abX + apY * abY) / abLenSquared;

        float2 d;
        d.x = a.x + t * abX;
        d.y = a.y + t * abY;

        double dis = length(p - d);
        return dis;
    }

    //计算局部标架下的两点距离
      inline double compute_localframe_length(float2& p0, float2& dir, float2& p1)
    {
        double norm = std::sqrt(dir.x * dir.x + dir.y * dir.y);
        if (norm < 0.000001f)
        {
            dir = { 1.0f, 0.0f };
        }
        float2 u = normalize(dir);         // 主方向
        float2 v = perpendicular(u);       // 垂直方向
        double dis0 = projectPointOnVector(p1, p0, p0 + u);
        double dis1 = projectPointOnVector(p1, p0, p0 + v);
        return dis0 > dis1 ? dis0 : dis1;
    }

    // 将 x 四舍五入保留 n 位有效数字
      inline float roundToSignificantFigures(float x, int n = 8) {
        if (x == 0.0f) return 0.0f;
        float d = std::ceil(std::log10(std::fabs(x)));
        int power = n - static_cast<int>(d);
        float magnitude = std::pow(10.0f, power);
        float shifted = std::round(x * magnitude);
        return shifted / magnitude;
    }
}

#endif // !
