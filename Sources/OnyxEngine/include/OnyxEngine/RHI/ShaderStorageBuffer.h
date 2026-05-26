#pragma once

#include "OnyxEngine/RHI/Backend.h"

#if defined(ONYX_BACKEND_OPENGL)
	#include "OnyxEngine/RHI/OpenGL/GLShaderStorageBuffer.h"
#else
	#include "OnyxEngine/RHI/Software/SWShaderStorageBuffer.h"
#endif

namespace OnyxEngine::RHI
{
#if defined(ONYX_BACKEND_OPENGL)
	using ShaderStorageBuffer = GLShaderStorageBuffer;
#else
	using ShaderStorageBuffer = SWShaderStorageBuffer;
#endif
}
