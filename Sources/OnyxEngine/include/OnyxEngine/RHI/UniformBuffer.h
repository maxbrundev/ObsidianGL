#pragma once

#include "OnyxEngine/RHI/Backend.h"

#if defined(ONYX_BACKEND_OPENGL)
	#include "OnyxEngine/RHI/OpenGL/GLUniformBuffer.h"
#else
	#include "OnyxEngine/RHI/Software/SWUniformBuffer.h"
#endif

namespace OnyxEngine::RHI
{
#if defined(ONYX_BACKEND_OPENGL)
	using UniformBuffer = GLUniformBuffer;
#else
	using UniformBuffer = SWUniformBuffer;
#endif
}
