#pragma once


#ifndef __PRECISION_DEFINITION_H__
#define __PRECISION_DEFINITION_H__

#include <vector>
#include <list>

#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <time.h>
#include <EigenUtil.h>


#define PI 3.141592f
#define INF 1E-12f
#define BOUNDARY 0.001f

namespace sk
{
	constexpr unsigned int MAX_ITER_BOUND = 20000;
	constexpr unsigned int MAX_ITER_DOMAIN = 20000;

#define GEO_ERROR cfloat(1e-6)   //几何精度
#define GEO_ANGLE cfloat(2.3560)   //特征角（夹角小于135°时，认为是特征角）
#define GEO_PARALLEL cfloat(1e-5)   //平行度精度（单精度）
}

#endif // !
