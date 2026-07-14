#pragma once

#include "OnyxRendering/RHI/Backend.h"

#if defined(ONYX_BACKEND_OPENGL)
	#include "OnyxRendering/RHI/OpenGL/GLUniformBuffer.h"
#else
	#include "OnyxRendering/RHI/Software/SWUniformBuffer.h"
#endif

namespace OnyxRendering::RHI
{
#if defined(ONYX_BACKEND_OPENGL)
	using UniformBuffer = GLUniformBuffer;
#else
	using UniformBuffer = SWUniformBuffer;
#endif
}
