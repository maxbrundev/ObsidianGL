#pragma once

#include "OnyxRendering/RHI/Backend.h"

#if defined(ONYX_BACKEND_OPENGL)
	#include "OnyxRendering/RHI/OpenGL/GLShaderStage.h"
#else
	#include "OnyxRendering/RHI/Software/SWShaderStage.h"
#endif

namespace OnyxRendering::RHI
{
#if defined(ONYX_BACKEND_OPENGL)
	using ShaderStage = GLShaderStage;
#else
	using ShaderStage = SWShaderStage;
#endif
}
