#pragma once

#include "OnyxRendering/RHI/Backend.h"

#if defined(ONYX_BACKEND_OPENGL)
	#include "OnyxRendering/RHI/OpenGL/GLShaderStorageBuffer.h"
#else
	#include "OnyxRendering/RHI/Software/SWShaderStorageBuffer.h"
#endif

namespace OnyxRendering::RHI
{
#if defined(ONYX_BACKEND_OPENGL)
	using ShaderStorageBuffer = GLShaderStorageBuffer;
#else
	using ShaderStorageBuffer = SWShaderStorageBuffer;
#endif
}
