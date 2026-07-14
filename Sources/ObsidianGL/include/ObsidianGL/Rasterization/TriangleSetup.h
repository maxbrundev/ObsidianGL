#pragma once

#include "ObsidianGL/Geometry/Triangle.h"

namespace ObsidianGL::Rasterization
{
	struct TriangleSetup
	{
		Geometry::Triangle Triangle;

		float InvW0 = 0.0f;
		float InvW1 = 0.0f;
		float InvW2 = 0.0f;

		float Depth0 = 0.0f;
		float Depth1 = 0.0f;
		float Depth2 = 0.0f;
	};
}
