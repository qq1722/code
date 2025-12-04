#ifndef SK_COMMON_EIGEN_UTIL_H
#define SK_COMMON_EIGEN_UTIL_H
#pragma warning(push)
#pragma warning(disable: 4251)
#pragma warning(disable: 26495)
#pragma warning(disable: 4819)
#pragma warning(disable: 4996)
#pragma warning(disable: 4005)
#pragma warning(disable: 4146)
#pragma warning(disable: 4244)
#pragma warning(disable: 4172)
#pragma warning(disable: 4267)
#pragma warning(disable: 6285)
#pragma warning(disable: 26817)
#pragma warning(disable: 26451)
#pragma warning(disable: 26454)
#pragma warning(disable: 26439)
#pragma warning(disable: 4828)
#pragma warning(disable: 4818)
#include <Eigen/Eigen>
#pragma warning(pop)

namespace sk
{
	using sbyte = unsigned char;
	using cfloat32 = float;
	using cfloat64 = double;
	using cfloat = cfloat32;
	using index_t = Eigen::Index;
	template<class T, int udim, int vdim>
	using cmatrixt = Eigen::Matrix<T, udim, vdim>;
	template<int udim, int vdim>
	using cmatrixf32 = Eigen::Matrix<cfloat32, udim, vdim>;
	template<int udim, int vdim>
	using cmatrixf64 = Eigen::Matrix<cfloat64, udim, vdim>;

	template<int udim, int vdim>
	using cmatrix = cmatrixt<cfloat, udim, vdim>;

	using cmatrix2d = cmatrixt<cfloat, 2, 2>;
	using cmatrix3d = cmatrixt<cfloat, 3, 3>;
	using cmatrix4d = cmatrixt<cfloat, 4, 4>;
	using cmatrix5d = cmatrixt<cfloat, 5, 5>;
	using cmatrix6d = cmatrixt<cfloat, 6, 6>;
	using cmatrixtd = cmatrixt<cfloat, Eigen::Dynamic, Eigen::Dynamic>;
	using Triplet = Eigen::Triplet<cfloat>;
	using SparseMatrix = Eigen::SparseMatrix<cfloat>;
	using DiagonalMatrix = Eigen::DiagonalMatrix<cfloat, Eigen::Dynamic>;
	using Transform2d = Eigen::Transform<cfloat, 2, Eigen::Affine, Eigen::DontAlign>;
	using Transform3d = Eigen::Transform<cfloat, 3, Eigen::Affine, Eigen::DontAlign>;

	template<class T, int size>
	using cvectort = Eigen::Matrix<T, size, 1>;


	using cvector2f = cvectort<float, 2>;
	using cvector3f = cvectort<float, 3>;
	using cvector4f = cvectort<float, 4>;
	using cvector5f = cvectort<float, 5>;
	using cvector6f = cvectort<float, 6>;
	using cvectortf = cvectort<float, Eigen::Dynamic>;

	using cvector2d = cvectort<cfloat, 2>;
	using cvector3d = cvectort<cfloat, 3>;
	using cvector4d = cvectort<cfloat, 4>;
	using cvector5d = cvectort<cfloat, 5>;
	using cvector6d = cvectort<cfloat, 6>;
	using cvectortd = cvectort<cfloat, Eigen::Dynamic>;
	using cvector33d = cvectort<cfloat, 33>;

	using cvector2c = cvectort<std::int8_t, 2>;
	using cvector3c = cvectort<std::int8_t, 3>;
	using cvector4c = cvectort<std::int8_t, 4>;
	using cvector5c = cvectort<std::int8_t, 5>;
	using cvector6c = cvectort<std::int8_t, 6>;
	using cvectortc = cvectort<std::int8_t, Eigen::Dynamic>;

	using cvector2uc = cvectort<std::uint8_t, 2>;
	using cvector3uc = cvectort<std::uint8_t, 3>;
	using cvector4uc = cvectort<std::uint8_t, 4>;
	using cvector5uc = cvectort<std::uint8_t, 5>;
	using cvector6uc = cvectort<std::uint8_t, 6>;
	using cvectortuc = cvectort<std::uint8_t, Eigen::Dynamic>;

	using cvector2s = cvectort<std::int16_t, 2>;
	using cvector3s = cvectort<std::int16_t, 3>;
	using cvector4s = cvectort<std::int16_t, 4>;
	using cvector5s = cvectort<std::int16_t, 5>;
	using cvector6s = cvectort<std::int16_t, 6>;
	using cvectorts = cvectort<std::int16_t, Eigen::Dynamic>;

	using cvector2us = cvectort<std::uint16_t, 2>;
	using cvector3us = cvectort<std::uint16_t, 3>;
	using cvector4us = cvectort<std::uint16_t, 4>;
	using cvector5us = cvectort<std::uint16_t, 5>;
	using cvector6us = cvectort<std::uint16_t, 6>;
	using cvectortus = cvectort<std::uint16_t, Eigen::Dynamic>;

	using cvector2i = cvectort<std::int32_t, 2>;
	using cvector3i = cvectort<std::int32_t, 3>;
	using cvector4i = cvectort<std::int32_t, 4>;
	using cvector5i = cvectort<std::int32_t, 5>;
	using cvector6i = cvectort<std::int32_t, 6>;
	using cvectorti = cvectort<std::int32_t, Eigen::Dynamic>;

	using cvector2ui = cvectort<std::uint32_t, 2>;
	using cvector3ui = cvectort<std::uint32_t, 3>;
	using cvector4ui = cvectort<std::uint32_t, 4>;
	using cvector5ui = cvectort<std::uint32_t, 5>;
	using cvector6ui = cvectort<std::uint32_t, 6>;
	using cvectortui = cvectort<std::uint32_t, Eigen::Dynamic>;

	using cvector2l = cvectort<std::int64_t, 2>;
	using cvector3l = cvectort<std::int64_t, 3>;
	using cvector4l = cvectort<std::int64_t, 4>;
	using cvector5l = cvectort<std::int64_t, 5>;
	using cvector6l = cvectort<std::int64_t, 6>;
	using cvectortl = cvectort<std::int64_t, Eigen::Dynamic>;

	using cvector2ul = cvectort<std::uint64_t, 2>;
	using cvector3ul = cvectort<std::uint64_t, 3>;
	using cvector4ul = cvectort<std::uint64_t, 4>;
	using cvector5ul = cvectort<std::uint64_t, 5>;
	using cvector6ul = cvectort<std::uint64_t, 6>;
	using cvectortul = cvectort<std::uint64_t, Eigen::Dynamic>;
}

namespace std
{
	template<typename T, int N>
	struct hash<sk::cvectort<T, N>>
	{
		std::hash<T> hasher;
		inline size_t operator()(const sk::cvectort<T, N>& p) const
		{
			size_t seed = 0;
			for (int i = 0; i < N; ++i)
				seed ^= hasher(p[i]) + 0x9e3779b9 + (seed << 6) + (seed >> 2);
			return seed;
		}
	};
}

#endif
