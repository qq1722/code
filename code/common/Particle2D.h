#pragma once

#ifndef _PARTICLE2D_H_
#define _PARTICLE2D_H_

#include <common/UtilMath.h>
#include <EigenUtil.h>

namespace sk
{
	class Particle2D
	{
	public:
		float2 pos;
		float2 vel;
		float2 acc;

		cfloat dens;
		cfloat pres;

		uint n_neigh;// number of neighbors

		bool is_boundary;
		bool is_feature;
		bool is_outdomain;

		Particle2D* next;
	};
}
#endif // !
