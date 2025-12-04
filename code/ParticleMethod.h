#pragma once


#ifndef __PARTICLEMETHOD_H__
#define __PARTICLEMETHOD_H__

#include <EigenUtil.h>
#include <common/BackgroundGrid.h>

namespace sk
{
    class ParticleMethod
    {
    public:
        ParticleMethod();
        ~ParticleMethod();

    public:
        bool Perform();

        void SetDebugMode(bool is_debug_mode = false, const std::string& debug_path = "");

        void ReadModelData(const std::string& file_path);

        //设置参数
        void SetSimulationParameters();

    private:
        bool Generate2DBgGrid();

        void GenerateParticles1();

        //为了方便测试，保证每次输入一致，这里读取粒子数据
        void ReadParticlesData_Domain(const std::string& file_path);
        void ReadParticlesData_Boundary(const std::string& file_path);

        //计算曲率
        void CalculateCurveCurvature();
        void CalculateCurveCurvature_v2();

        void Relaxation();

        void EstimateBoundaryParticleNum_MeshSize();

        void EstimateDomainParticleNum_Eular();

        void CalculateDensity();

        void NormalizeDomain();

        //等边三角形面积计算
        cfloat CalculateTriangleArea(cfloat side);

        //点云三角化
        void Triangulation_Triangle();

        void CalculateModelBox();

        void RemoveParticlesOutOfDomain();

        void ReorderBoundaryPoints();

        void CalculateBoundaryPoints1();

        void write_stl_2d(const std::string& file_path, std::vector<cvector2d>& vertices,
            std::vector<cvector3i>& triangle_indices);

    private:
        // 计算两个向量的夹角（弧度）
        cfloat AngleBetween(const cvector2d& p1, const cvector2d& p2, const cvector2d& p3);

        //去除两个点集中重复的点
        void RemoveDuplicatePoints(std::vector<cvector2d>& points0, std::vector<cvector2d>& points1);

       
    private:
        cfloat m_box_model[4]; //模型包围盒尺寸 0:x最小值，1:x最大值，2:y最小值，3:y最大值
        cfloat m_box_outflow[4];//外场包围盒尺寸

        std::vector<cfloat> m_2d_curvatures;//曲率
        std::vector<cvector2d> m_2d_feature_points;//特征点
        std::vector<bool> m_2d_feature_flags;//特征点标记

        std::vector<cvector2d> m_2d_geometry;//2维曲线多边形（2d几何）
        std::vector<cvector2d> m_2d_indomain_particles; // 初始计算域随机粒子
        std::vector<cvector2d> m_2d_boundary_particles;  // 边界粒子
        std::vector<cvector2d> m_2d_particles; // 所有计算粒子
        std::vector<cvector2d> m_2d_particle_refined; 
        bool is_debug_mode = false;
        std::string m_debug_path = "D:/data/particlemethod/debug_quad/";
        unsigned int m_simulation_type = 0;//1:内流，0:外流
        unsigned int m_dim = 2; //维度

        size_t m_particle_num = 0; //粒子数量
        size_t m_indomain_particle_num = 0; //计算域内粒子数量
        size_t m_boundary_particle_num = 0; //边界粒子数量
        size_t m_max_iteration_num = 2000; 
        cfloat m_area_indomain; //计算区域内面积
        cfloat m_area_boundarydomain; //计算域边界面积
        cfloat m_boundary_quality;//边界质量
        cfloat m_domain_quality;//计算域质量

        cfloat m_constant_density; //常数密度
        cfloat m_particle_mass; //粒子质量
        cfloat m_max_size;//最大网格尺寸（平均网格尺寸）
        cfloat m_min_size;//最小网格尺寸
        cfloat m_growth_rate;//尺寸增长率
        cfloat m_adaptive_angle;//自适应角度
        cfloat m_D;//尺寸场系数

        //三角形数据
        std::vector<cvector2d> m_2d_triangle_vertices; // 三角形顶点
        std::vector<cvector3i> m_2d_triangle_indices; // 三角形索引

        BGrid2D* m_2d_background_grid; // 二维标量背景网格
        int* m_bgrid_cell_flag;//二维标量背景栅格单元标记
        sk::cvector2ui m_bgrid_size ; // 二维标量背景栅格尺寸
        cfloat m_bgrid_cell_size ; // 二维标量背景栅格单元尺寸
    };
}

#endif // !
