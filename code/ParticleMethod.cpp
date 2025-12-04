
#include <iostream>
#include <fstream>
#include <vector>
#include <set>
#include <random>
#include "ParticleMethod.h"
#include <ParticleSystem2D.h>
#include <corecrt_math_defines.h>
#include <common/MarchingSquares.h>
#include <common/Precisions.h>
#include <common/SPHKernel.cuh>
#include <unordered_set>
#include <common/Foundation.cuh>
#include <nanoflann/nanoflann.hpp>
#include "triangle.h"

namespace nanoflann
{
    template <typename T>
    struct PointCloud
    {
        struct Point
        {
            T  x, y, z;
        };

        std::vector<Point>  pts;

        // Must return the number of data points
        inline size_t kdtree_get_point_count() const { return pts.size(); }

        // Returns the dim'th component of the idx'th point in the class:
        // Since this is inlined and the "dim" argument is typically an immediate value, the
        //  "if/else's" are actually solved at compile time.
        inline T kdtree_get_pt(const size_t idx, const size_t dim) const
        {
            if (dim == 0) return pts[idx].x;
            else if (dim == 1) return pts[idx].y;
            else return pts[idx].z;
        }

        // Optional bounding-box computation: return false to default to a standard bbox computation loop.
        //   Return true if the BBOX was already computed by the class and returned in "bb" so it can be avoided to redo it again.
        //   Look at bb.size() to find out the expected dimensionality (e.g. 2 or 3 for point clouds)
        template <class BBOX>
        bool kdtree_get_bbox(BBOX& /* bb */) const { return false; }

    };
}

namespace sk
{
    ParticleMethod::ParticleMethod()
    {
    }

    ParticleMethod::~ParticleMethod()
    {
    }

    //设置参数
    void ParticleMethod::SetSimulationParameters()
    {
        m_simulation_type = 1; 
        m_constant_density = 10000.0; 
        m_particle_mass = 1.0; 
        m_max_size = 0.006; 
        m_min_size = m_max_size * 0.100; 
        m_bgrid_cell_size = m_max_size * 0.5;
        m_growth_rate = 1.05; 
        m_adaptive_angle = 0.17452;
        m_D = 0.00005;
    }

    void ParticleMethod::SetDebugMode(bool is_debug_mode, const std::string& debug_path)
    {
        is_debug_mode = is_debug_mode;
        m_debug_path = debug_path;
    }

    void ParticleMethod::ReadModelData(const std::string& file_path)
    {
        std::string type = file_path.substr(file_path.find_last_of(".") + 1);
        if (type != "dat")
        {
            std::cout << "Error: file type is not x" << std::endl;
            return;
        }
        std::ifstream ifs(file_path, std::ios::in);
        if (!ifs.is_open())
        {
            std::cout << "Error: file open failed" << std::endl;
            return;
        }

        int num_points;
        ifs >> num_points;
        m_2d_geometry.resize(num_points);
        int count = 0;
        while (count < num_points)
        {
            cfloat x, y, z;
            ifs >> x >> y >> z;
            m_2d_geometry[count++] = cvector2d({ x, y });
        }
        ifs.close();
        cfloat dis = (m_2d_geometry[0] - m_2d_geometry[m_2d_geometry.size() - 1]).norm();

        //保证几何封闭
        if (dis > 1e-6)
        {
            m_2d_geometry.emplace_back(m_2d_geometry[0]);
        }
    }

    // 计算两个向量的夹角（弧度）
    cfloat ParticleMethod::AngleBetween(const cvector2d& p1, const cvector2d& p2, const cvector2d& p3)
    {
        // 向量p1->p2
        cvector2d p1_p2 = p1 - p2;
        // 向量p2->p3
        cvector2d p2_p3 = p3 - p2;
        // 计算点积和模长
        cfloat dot = p1_p2.dot(p2_p3);
        cfloat mag1 = p1_p2.norm();
        cfloat mag2 = p2_p3.norm();
        // 返回夹角（弧度）
        cfloat angle = std::min(dot / (mag1 * mag2), cfloat(1.0));
        angle = std::max(angle, cfloat(-1.0));
        angle = std::min(angle, cfloat(1.0));
        return std::acos(angle);
    }

   

    void ParticleMethod::RemoveDuplicatePoints(std::vector<cvector2d>& points0, std::vector<cvector2d>& points1)
    {
        // 自定义哈希函数
        struct PairHash {
            size_t operator()(const cvector2d& p) const {
                return std::hash<cfloat>()(round(p.x() / GEO_ERROR)) ^ std::hash<cfloat>()(round(p.y() / GEO_ERROR));
            }
        };

        // 自定义比较函数
        struct PairEqual {
            bool operator()(const cvector2d& p1, const cvector2d& p2) const {
                return fabs(p1.x() - p2.x()) < GEO_ERROR && fabs(p1.y() - p2.y()) < GEO_ERROR;
            }
        };

        std::unordered_set<cvector2d, PairHash, PairEqual> pointSet;
        // 将第一个点集插入哈希集合
        for (const auto& point : points0) {
            pointSet.insert(point);
        }

        // 检查第二个点集是否有相同点
        for (int i = points1.size() - 1; i >= 0; --i)
        {
            if (pointSet.find(points1[i]) != pointSet.end())
            {
                points1.erase(points1.begin() + i);
            }
        }
    }

    //计算曲线曲率
    void ParticleMethod::CalculateCurveCurvature_v2()
    {
        // 计算非均匀一阶导数
        auto computeFirstDerivative = [](const std::vector<cfloat>& x, const std::vector<cfloat>& y) {
            int n = x.size();
            std::vector<cfloat> dy_dx(n, 0.0);

            for (int i = 1; i < n - 1; ++i) {
                cfloat h1 = x[i] - x[i - 1];
                cfloat h2 = x[i + 1] - x[i];
                dy_dx[i] = ((-h2 / (h1 * (h1 + h2))) * y[i - 1] +
                    ((h2 - h1) / (h1 * h2)) * y[i] +
                    (h1 / (h2 * (h1 + h2))) * y[i + 1]);
            }

            // 端点使用前向/后向差分
            dy_dx[0] = (y[1] - y[0]) / (x[1] - x[0]);
            dy_dx[n - 1] = (y[n - 1] - y[n - 2]) / (x[n - 1] - x[n - 2]);

            return dy_dx;
            };

        auto computeSecondDerivative = [](const std::vector<cfloat>& x, const std::vector<cfloat>& y) {
            int n = x.size();
            std::vector<cfloat> d2y_dx2(n, 0.0);

            for (int i = 1; i < n - 1; ++i) {
                cfloat h1 = x[i] - x[i - 1];
                cfloat h2 = x[i + 1] - x[i];
                d2y_dx2[i] = (2 * (y[i - 1] / (h1 * (h1 + h2)) -
                    y[i] * (1 / (h1 * h2) + 1 / (h2 * h1)) +
                    y[i + 1] / (h2 * (h1 + h2))));
            }

            // 端点的二阶导数设为 0
            d2y_dx2[0] = 0.0;
            d2y_dx2[n - 1] = 0.0;

            return d2y_dx2;
            };

        // 计算曲率
        auto computeCurvature = [&computeFirstDerivative, &computeSecondDerivative](const std::vector<cfloat>& x, const std::vector<cfloat>& y) {
            int n = x.size();
            std::vector<cfloat> curvature(n, 0.0);

            std::vector<cfloat> x_prime = computeFirstDerivative(x, x);
            std::vector<cfloat> y_prime = computeFirstDerivative(x, y);
            std::vector<cfloat> x_double_prime = computeSecondDerivative(x, x);
            std::vector<cfloat> y_double_prime = computeSecondDerivative(x, y);

            for (int i = 0; i < n; ++i) {
                cfloat denominator = std::pow(x_prime[i] * x_prime[i] + y_prime[i] * y_prime[i], 1.5);
                if (denominator != 0) {
                    curvature[i] = (x_prime[i] * y_double_prime[i] - y_prime[i] * x_double_prime[i]) / denominator;
                }
                else {
                    curvature[i] = 0.0; // 避免除零错误
                }
            }

            return curvature;
            };
        std::vector<cfloat>xs(m_2d_geometry.size(), 0.0);
        std::vector<cfloat>ys(m_2d_geometry.size(), 0.0);
        for (size_t i = 0; i < m_2d_geometry.size(); ++i)
        {
            xs[i] = m_2d_geometry[i].x();
            ys[i] = m_2d_geometry[i].y();
        }
        m_2d_curvatures = computeCurvature(xs, ys);
    }

    void ParticleMethod::CalculateCurveCurvature()
    {
        // 计算两点之间的距离
        auto distance = [](const cvector2d& p1, const cvector2d& p2) {
            return (p1 - p2).norm();
            };

        //为了保证封闭，首尾端点重复,暂时先去掉尾点
        m_2d_geometry.pop_back();
        size_t n = m_2d_geometry.size();
        m_2d_curvatures.clear();
        m_2d_curvatures.resize(n);
        if (n < 3) {
            // 曲率定义需要至少3个点
            throw std::invalid_argument("At least 3 points are required to calculate curvature.");
        }
        m_2d_feature_flags.clear();
        m_2d_feature_flags.resize(n, false);
        for (size_t i = 0; i < n; ++i)
        {
            cvector2d p1 = m_2d_geometry[(i + n - 1) % n];
            cvector2d p2 = m_2d_geometry[i];
            cvector2d p3 = m_2d_geometry[(i + 1) % n];
            cfloat d1 = (p1 - p2).norm();
            cfloat d2 = (p2 - p3).norm();
            cfloat angle = AngleBetween(p1, p2, p3);
            if (angle < GEO_ANGLE)
            {
                m_2d_feature_points.emplace_back(p2);
                m_2d_feature_flags[i] = true;
            }
            else if (angle >= (M_PI - m_adaptive_angle))
            {
                m_2d_curvatures[i] = 0.0000001;
                continue;
            }
            cfloat avgLength = (d1 + d2) / 2.0;
            cfloat curvature = (M_PI - angle) / avgLength;
            m_2d_curvatures[i] = curvature;
        }
        //添加尾点数据
        m_2d_curvatures.emplace_back(m_2d_curvatures[0]);
        m_2d_geometry.emplace_back(m_2d_geometry[0]);
        m_2d_feature_flags.emplace_back(m_2d_feature_flags[0]);
    }

    void ParticleMethod::Relaxation()
    {
        m_2d_particles.clear();
        m_2d_particles.reserve(m_particle_num);
        m_2d_particles.insert(m_2d_particles.end(), m_2d_indomain_particles.begin(), m_2d_indomain_particles.end());
        m_2d_particles.insert(m_2d_particles.end(), m_2d_boundary_particles.begin(), m_2d_boundary_particles.end());

        std::array<unsigned, 2> bgrid_size = { m_bgrid_size.x(), m_bgrid_size.y() };
        std::array<cfloat, 2> model_size = { m_box_model[1], m_box_model[3] };
        std::shared_ptr<SPHSystem2D> sph = std::make_shared<SPHSystem2D>();
        sph->init_particels(m_2d_boundary_particles, m_2d_indomain_particles, m_2d_feature_points);
        sph->init_param(m_max_size, m_particle_num, m_constant_density, m_boundary_particle_num, m_max_iteration_num,
            bgrid_size,
            m_bgrid_cell_size,
            model_size
        );

        sph->set_bgrid(m_2d_background_grid, m_bgrid_cell_flag);
        sph->set_boundary(m_2d_geometry);

        {
            std::cout << "Using CPU to generate triangle mesh..." << std::endl;
            sph->relaxation_2dt_cpu();
        }
        
        m_2d_particle_refined.clear();
        m_2d_particle_refined.resize(m_particle_num);
        for (int i = 0; i < m_particle_num; ++i)
        {
            m_2d_particle_refined[i] = cvector2d({ sph->hMem[i].pos.x, sph->hMem[i].pos.y });
        }
        
    }

    void ParticleMethod::NormalizeDomain()
    {
        if (m_2d_geometry.empty()) return;

        // 1. 找到点集的 x 和 y 方向的最小值
        cfloat minX = m_2d_geometry[0].x();
        cfloat minY = m_2d_geometry[0].y();
        for (const auto& point : m_2d_geometry)
        {
            minX = std::min(minX, point.x());
            minY = std::min(minY, point.y());
        }

        // 2. 平移点集，使最小点移到原点
        for (auto& point : m_2d_geometry)
        {
            point.x() -= minX;
            point.y() -= minY;
        }

        // 3. 计算平移后点集的最大边界值
        cfloat maxCoord = 0;
        for (const auto& point : m_2d_geometry)
        {
            maxCoord = std::max(maxCoord, std::max(point.x(), point.y()));
        }

        // 4. 归一化，将所有坐标缩放到 [0, 1]
        for (auto& point : m_2d_geometry)
        {
            point.x() = point.x() / maxCoord;
            point.y() = point.y() / maxCoord;
        }

        //5. 将点集原点平移到（0.1，0.1）位置
        for (auto& point : m_2d_geometry)
        {
            point.x() += (m_bgrid_cell_size * 3.0);
            point.y() += (m_bgrid_cell_size * 3.0);
        }
        //计算包围盒
        CalculateModelBox();
      
    }

    //等边三角形面积计算
    cfloat ParticleMethod::CalculateTriangleArea(cfloat side)
    {
        return (std::sqrt(3) / 4) * side * side;
    }


    //计算模型包围盒
    void ParticleMethod::CalculateModelBox()
    {
        m_box_model[0] = std::numeric_limits<cfloat>::max();
        m_box_model[1] = -std::numeric_limits<cfloat>::max();
        m_box_model[2] = std::numeric_limits<cfloat>::max();
        m_box_model[3] = -std::numeric_limits<cfloat>::max();
        for (const auto& point : m_2d_geometry)
        {
            m_box_model[0] = std::min(m_box_model[0], point.x());
            m_box_model[1] = std::max(m_box_model[1], point.x());
            m_box_model[2] = std::min(m_box_model[2], point.y());
            m_box_model[3] = std::max(m_box_model[3], point.y());
        }
    }

    void ParticleMethod::CalculateDensity()
    {
        m_constant_density = 0.3 / (m_max_size * m_max_size);
    }

    bool ParticleMethod::Generate2DBgGrid()
    {
        cfloat box_x_max = m_box_model[1];
        cfloat box_y_max = m_box_model[3];
        unsigned grid_x_num = (unsigned)(box_x_max / m_bgrid_cell_size) + 3;
        unsigned grid_y_num = (unsigned)(box_y_max / m_bgrid_cell_size) + 3;
        m_bgrid_size = sk::cvector2ui(grid_x_num, grid_y_num);

        m_2d_background_grid = (BGrid2D*)malloc(sizeof(BGrid2D) * grid_x_num * grid_y_num);

        sk::MarchingSquares ms;
        ms.set_params(grid_x_num, grid_y_num, m_bgrid_cell_size, m_2d_geometry);
        ms.perform();
        ms.calc_sdf(m_2d_background_grid);
        m_bgrid_cell_flag = ms.get_cell_flag();

        return true;
    }

    bool ParticleMethod::Perform()
    {
        NormalizeDomain();

        //开始生成网格
        std::cout<<"Start Generate Grid..."<<std::endl;
        std::clock_t start_time = std::clock();
        //计算曲率
        CalculateCurveCurvature();

        //生成背景网格
        Generate2DBgGrid();

        CalculateDensity();

        EstimateBoundaryParticleNum_MeshSize();
        EstimateDomainParticleNum_Eular();

        //生成粒子
        if (true)
        {
            CalculateBoundaryPoints1();
            GenerateParticles1();
        }
        else
        {
            //直接读取粒子数据
            ReadParticlesData_Boundary("D:/data/particlemethod/debug_quad/particles_boundary.xyz");
            ReadParticlesData_Domain("D:/data/particlemethod/debug_quad/particles_indomain.xyz");
        }
        RemoveDuplicatePoints(m_2d_feature_points, m_2d_boundary_particles);
        m_boundary_particle_num = m_2d_boundary_particles.size() + m_2d_feature_points.size();
        m_particle_num = m_indomain_particle_num + m_boundary_particle_num;

        Relaxation();

        ReorderBoundaryPoints();

        RemoveParticlesOutOfDomain();
        //三角化
        Triangulation_Triangle();
      
        std::clock_t end_time = std::clock();
        std::cout << "Total time: " << (end_time - start_time) / (cfloat)CLOCKS_PER_SEC << "s" << std::endl;
        write_stl_2d(m_debug_path + "mesh.stl", m_2d_triangle_vertices, m_2d_triangle_indices);
        return true;
    }

    //写出STL格式文件
    void ParticleMethod::write_stl_2d(const std::string& file_path, std::vector<cvector2d>& vertices,
        std::vector<cvector3i>& triangle_indices)
    {
        //写出stl文件
        std::ofstream ofs(file_path, std::ios::out | std::ios::binary);
        if (!ofs.is_open())
        {
            std::cout << "Error: file open failed" << std::endl;
            return;
        }

        // 1. 写入文件头
        ofs << "solid " << std::endl;

        // 2. 写入三角形
        for (int i = 0; i < triangle_indices.size(); ++i)
        {
            int v0 = triangle_indices[i][0];
            int v1 = triangle_indices[i][1];
            int v2 = triangle_indices[i][2];
            ofs << "facet normal 0 0 0" << std::endl;
            ofs << "outer loop" << std::endl;
            ofs << "vertex " << vertices[v0].x() << " " << vertices[v0].y() << " 0.0" << std::endl;
            ofs << "vertex " << vertices[v1].x() << " " << vertices[v1].y() << " 0.0" << std::endl;
            ofs << "vertex " << vertices[v2].x() << " " << vertices[v2].y() << " 0.0" << std::endl;
            ofs << "endloop" << std::endl;
            ofs << "endfacet" << std::endl;
        }

        // 3. 写入文件尾
        ofs << "endsolid " << std::endl;

        ofs.close();
    }

    void ParticleMethod::EstimateBoundaryParticleNum_MeshSize()
    {
        cfloat total_quality1 = 0.0;
        for (unsigned i = 0; i < m_2d_geometry.size(); ++i)
        {
            cvector2d& p0 = m_2d_geometry[i];
            cvector2d& p1 = m_2d_geometry[(i + 1) % m_2d_geometry.size()];

            cfloat mesh_size_abg1 = m_max_size;

            cfloat edge_length = (p1 - p0).norm();
            cfloat quality1 = edge_length / mesh_size_abg1;

            total_quality1 += quality1;
        }
        m_boundary_particle_num = size_t(total_quality1 + 1);
        m_boundary_particle_num = total_quality1 * 1.06;
    }

    void ParticleMethod::ReadParticlesData_Boundary(const std::string& file_path)
    {
        std::ifstream fin(file_path);
        if (!fin)
        {
            std::cout << "Failed to open file: " << file_path << std::endl;
            return;
        }

        std::string line;
        while (std::getline(fin, line))
        {
            std::istringstream iss(line);
            cvector2d p;
            iss >> p.x() >> p.y();
            m_2d_boundary_particles.emplace_back(p);
        }
        fin.close();
        m_boundary_particle_num = (size_t)m_2d_boundary_particles.size();

    }

    void ParticleMethod::ReadParticlesData_Domain(const std::string& file_path)
    {
        std::ifstream fin(file_path);
        if (!fin)
        {
            std::cout << "Failed to open file: " << file_path << std::endl;
            return;
        }

        std::string line;
        while (std::getline(fin, line))
        {
            std::istringstream iss(line);
            cvector2d p;
            iss >> p.x() >> p.y();
            m_2d_indomain_particles.emplace_back(p);
        }
        fin.close();
        m_indomain_particle_num = (size_t)m_2d_indomain_particles.size();
        m_particle_num = m_indomain_particle_num + m_boundary_particle_num;
       
    }

    void ParticleMethod::GenerateParticles1()
    {
        m_2d_indomain_particles.resize(m_indomain_particle_num);
        cfloat outfield_box[4];
        if (m_simulation_type)
        {
            outfield_box[0] = m_box_model[0];
            outfield_box[1] = m_box_model[1];
            outfield_box[2] = m_box_model[2];
            outfield_box[3] = m_box_model[3];
        }
        // 创建随机数生成器
        std::random_device rd;  // 使用随机设备获取种子
        std::mt19937 gen(rd()); // 使用Mersenne Twister引擎
        std::uniform_real_distribution<> disx(outfield_box[0], outfield_box[1]); // 定义分布范围
        std::uniform_real_distribution<> disy(outfield_box[2], outfield_box[3]); // 定义分布范围
        {
            sk::cvector2ui bgrid_size(m_bgrid_size.x() - 1, m_bgrid_size.y() - 1);
            uint i = 0;
            while (i < m_indomain_particle_num)
            {
                cfloat x = disx(gen);
                cfloat y = disy(gen);
                cvector2d grid_pos(x, y);
                unsigned hash_value = calc_grid_hashvalue(grid_pos, m_bgrid_cell_size, bgrid_size);
                int& label = m_bgrid_cell_flag[hash_value];
                if (m_simulation_type)
                {
                    if (label == 1) ///内流
                    {
                        m_2d_indomain_particles[i] = cvector2d(x, y);
                        ++i;
                    }
                }
                else
                {
                    if (label == -1)//外流
                    {
                        m_2d_indomain_particles[i] = cvector2d(x, y);
                        ++i;
                    }
                }
            }
        }
      
    }

    void ParticleMethod::EstimateDomainParticleNum_Eular()
    {
        m_domain_quality = 0.0;
        cfloat total_domain_triangle = 0.0;
        cfloat cell_area = m_bgrid_cell_size * m_bgrid_cell_size * 0.9;
        unsigned ps[4];
        unsigned grid_x_num = m_bgrid_size.x();
        unsigned grid_y_num = m_bgrid_size.y();
        for (unsigned j = 0; j < grid_y_num - 1; ++j)
        {
            for (unsigned i = 0; i < grid_x_num - 1; ++i)
            {
                int& label = m_bgrid_cell_flag[i + j * (grid_x_num - 1)];
                if (label == -1 || label == 0)
                    continue;

                ps[0] = j * grid_x_num + i;
                ps[1] = (j + 1) * grid_x_num + i;
                ps[2] = (j + 1) * grid_x_num + i + 1;
                ps[3] = j * grid_x_num + i + 1;

                cfloat area = CalculateTriangleArea(m_max_size);
                cfloat num = cell_area / area;
                if (label == 1)
                {
                    total_domain_triangle += num;
                }
            }
        }

        m_particle_num = (size_t)((total_domain_triangle + m_boundary_particle_num + 2) / 2);
        m_indomain_particle_num = m_particle_num - m_boundary_particle_num;
    }

    void ParticleMethod::RemoveParticlesOutOfDomain()
    {
        
        sk::cvector2ui bgrid_size(m_bgrid_size.x() - 1, m_bgrid_size.y() - 1);
        for (int i = m_2d_indomain_particles.size(); i >= 0; --i)
        {
            cvector2d& p = m_2d_particle_refined[i];
            unsigned hash_value = calc_grid_hashvalue(p, m_bgrid_cell_size, bgrid_size);
            int& label = m_bgrid_cell_flag[hash_value];
            if (label == -1)
            {
                m_2d_particle_refined.erase(m_2d_particle_refined.begin() + i);
            }
        }
        m_particle_num = m_2d_particle_refined.size();
        m_indomain_particle_num = m_particle_num - m_boundary_particle_num;
       
    }

    void ParticleMethod::ReorderBoundaryPoints()
    {
        cfloat ANGLE_ERROR = 0.3490;
        std::vector<cvector2d> boundary_points(m_boundary_particle_num);
        std::vector<bool> is_visited(m_boundary_particle_num, false);
        for (size_t i = 0; i < m_boundary_particle_num; ++i)
        {
            boundary_points[i] = m_2d_particle_refined[m_indomain_particle_num + i];
        }

        typedef nanoflann::KDTreeSingleIndexDynamicAdaptor<
            nanoflann::L2_Simple_Adaptor<cfloat, nanoflann::PointCloud<cfloat> >,
            nanoflann::PointCloud<cfloat>,
            2 /* dim */
        > my_kd_tree_t;
        std::shared_ptr< my_kd_tree_t> index;
        nanoflann::PointCloud<cfloat> cloud;

        // construct a kd-tree index:
        index = std::make_shared<my_kd_tree_t>(2 /*dim*/, cloud, nanoflann::KDTreeSingleIndexAdaptorParams(10 /* max leaf */));

        // Generate points:
        cloud.pts.resize(m_boundary_particle_num);
        for (size_t i = 0; i < m_boundary_particle_num; ++i)
        {
            auto& p = boundary_points[i];
            cloud.pts[i].x = p.x();
            cloud.pts[i].y = p.y();
        }

        // add points in chunks at a time
        size_t chunk_size = 100;
        for (size_t i = 0; i < m_boundary_particle_num; i = i + chunk_size)
        {
            size_t end = std::min(size_t(i + chunk_size), size_t(m_boundary_particle_num - 1));
            // Inserts all points from [i, end]
            index->addPoints(i, end);
        }

        std::vector<cvector2d> boundary_points_ordered;
        boundary_points_ordered.reserve(m_boundary_particle_num);
        boundary_points_ordered.emplace_back(boundary_points[0]);
        is_visited[0] = true;
        cfloat query_pt[2] = { boundary_points_ordered[0].x(), boundary_points_ordered[0].y() };
        const size_t num_results = 8;
        size_t ret_index1[num_results];
        cfloat out_dist_sqr1[num_results];
        nanoflann::KNNResultSet<cfloat> resultSet1(num_results);
        resultSet1.init(ret_index1, out_dist_sqr1);
        index->findNeighbors(resultSet1, query_pt, nanoflann::SearchParams(10));
        for(size_t i = 1; i < num_results; ++i)
        {
            if (out_dist_sqr1[i] > 0.00000001)
            {
                boundary_points_ordered.emplace_back(boundary_points[ret_index1[1]]);
                is_visited[ret_index1[1]] = true;
                break;
            }
        }
        std::map<cfloat, size_t> dist_map;
        for (size_t i = 1; i < m_boundary_particle_num; ++i)
        {
            cvector2d p0 = boundary_points_ordered[i - 1];
            cvector2d p1 = boundary_points_ordered[i];
            query_pt[0] = p1.x();
            query_pt[1] = p1.y();
            size_t ret_index[num_results];
            cfloat out_dist_sqr[num_results];
            nanoflann::KNNResultSet<cfloat> resultSet(num_results);
            resultSet.init(ret_index, out_dist_sqr);
            index->findNeighbors(resultSet, query_pt, nanoflann::SearchParams(10));

            bool is_found = false;
            for (size_t j = 1; j < num_results; ++j)
            {
                if (is_visited[ret_index[j]])
                    continue;
                /*if (out_dist_sqr[j] < 0.00000001)
                    continue;*/

                cvector2d p2 = boundary_points[ret_index[j]];
                //计算夹角
                cvector2d v1 = p1 - p0;
                cvector2d v2 = p2 - p0;
                
                cfloat cos_theta = v1.dot(v2) / (v1.norm() * v2.norm());
                cos_theta = std::min(std::max(cos_theta, cfloat(-1.0)), cfloat(1.0));
                cfloat theta = std::acos(cos_theta);

                if (std::abs(theta) < ANGLE_ERROR)
                {
                    boundary_points_ordered.emplace_back(p2);
                    is_visited[ret_index[j]] = true;
                    is_found = true;
                    break;
                }
            }
            if (is_found)
                continue;
            //如果没有找到合适的点，则添加最近点
            for (size_t j = 0; j < num_results; ++j)
            {
                if (is_visited[ret_index[j]])
                    continue;
                /*if (out_dist_sqr[j] < 0.00000001)
                    continue;*/
                boundary_points_ordered.emplace_back(boundary_points[ret_index[j]]);
                is_visited[ret_index[j]] = true;
                is_found = true;
                break;
            }
            //说明已经到了端点，直接break
            /*if (!is_found)
                break;*/
        }
       
        m_2d_particle_refined.erase(m_2d_particle_refined.begin() + m_indomain_particle_num, m_2d_particle_refined.end());
        m_2d_particle_refined.insert(m_2d_particle_refined.end(), boundary_points_ordered.begin(), boundary_points_ordered.end());
        m_boundary_particle_num = boundary_points_ordered.size();
        m_particle_num = m_2d_particle_refined.size();
    }

    void ParticleMethod::Triangulation_Triangle()
    {
        // 输入数据
        triangulateio in, out;

        // 初始化为零
        memset(&in, 0, sizeof(triangulateio));
        memset(&out, 0, sizeof(triangulateio));

        // 设定顶点个数
        in.numberofpoints = m_2d_particle_refined.size();
        in.pointlist = (double*)malloc(in.numberofpoints * 2 * sizeof(double));

        for (size_t i = 0; i < in.numberofpoints; ++i)
        {
            in.pointlist[i * 2 + 0] = m_2d_particle_refined[i].x();
            in.pointlist[i * 2 + 1] = m_2d_particle_refined[i].y();
        }
        
        int num_segments = m_2d_particle_refined.size() - m_indomain_particle_num;
        in.numberofsegments = num_segments;
        in.segmentlist = (int*)malloc(in.numberofsegments * 2 * sizeof(int));
        for (int i = 0; i < num_segments - 1; ++i)
        {
            in.segmentlist[i * 2 + 0] = m_indomain_particle_num + i;
            in.segmentlist[i * 2 + 1] = m_indomain_particle_num + i + 1;
        }
        in.segmentlist[num_segments * 2 - 2] = m_indomain_particle_num + num_segments - 1;
        in.segmentlist[num_segments * 2 - 1] = m_indomain_particle_num;
       
        triangulate(const_cast<char*>("pq"), &in, &out, nullptr);

        for (int i = 0; i < out.numberofpoints; ++i)
        {
            m_2d_triangle_vertices.emplace_back(out.pointlist[i * 2 + 0], out.pointlist[i * 2 + 1]);
        }
        for (int i = 0; i < out.numberoftriangles; ++i)
        {
            int i0 = out.trianglelist[i * 3 + 0]-1;
            int i1 = out.trianglelist[i * 3 + 1]-1;
            int i2 = out.trianglelist[i * 3 + 2]-1;
            cvector3i t(i0, i1, i2);
            m_2d_triangle_indices.emplace_back(t);
        }

        // 释放资源
        free(in.pointlist);
        free(in.segmentlist);
        free(out.pointlist);
        free(out.trianglelist);
    }

    namespace
    {
        cvector2d interpolate(cvector2d& aPoint, cvector2d& bPoint, cfloat aValue, cfloat bValue, cfloat iso) {

            if (iso == aValue)
                return aPoint;
            if (iso == bValue)
                return bPoint;
            cfloat mu;
            cvector2d newPoint;
            mu = (iso - aValue) / (bValue - aValue);
            newPoint = aPoint + mu * (bPoint - aPoint);
            return newPoint;
        }
    }
    void ParticleMethod::CalculateBoundaryPoints1()
    {
        m_2d_boundary_particles.clear();
        //这里实现BertianCurve算法

        std::vector<cfloat> param;
        param.push_back(0);
        int ncurve = m_2d_geometry.size();
        for (int i = 1; i < ncurve; ++i) {
            param.push_back(param.back() + (m_2d_geometry[i - 1] - m_2d_geometry[i]).norm());
        }

        auto find_span = [&param](cfloat u) {
            int low = 0;
            int high = param.size() - 1;
            if (u <= param[low])
                return 0;
            else if (u >= param[high]) {
                return high;
            }
            int mid = (int)std::floor((low + high) / 2.0);
            while (u < param[mid] || u >= param[mid + 1])
            {
                if (u < param[mid])
                {
                    high = mid;
                }
                else
                {
                    low = mid;
                }
                mid = (int)std::floor((low + high) / 2.0);
            }
            return mid;
            };
        m_2d_boundary_particles.push_back(m_2d_geometry[0]);
        cfloat total_len = param.back();
        double mesh_size = (total_len / cfloat(m_boundary_particle_num));
        cfloat curlen = mesh_size;
        for (int i = 1; i < m_boundary_particle_num; ++i) {
            if (curlen > total_len) {
                curlen = curlen - total_len;
            }
            int id = find_span(curlen);
            if (id < param.size() - 1)
            {
                m_2d_boundary_particles.push_back(interpolate(m_2d_geometry[id], m_2d_geometry[id + 1], param[id], param[id + 1], curlen));
            }
            else
            {
                m_2d_boundary_particles.push_back(m_2d_geometry.back());
            }
            curlen += mesh_size;
        }

        //去除重复特征点
        RemoveDuplicatePoints(m_2d_feature_points, m_2d_boundary_particles);
        m_boundary_particle_num = m_2d_boundary_particles.size() + m_2d_feature_points.size();
       
    }
}