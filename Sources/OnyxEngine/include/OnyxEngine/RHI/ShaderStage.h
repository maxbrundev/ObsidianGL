#pragma once

#include "OnyxEngine/RHI/Backend.h"

#if defined(ONYX_BACKEND_OPENGL)
	#include "OnyxEngine/RHI/OpenGL/GLShaderStage.h"
#else
	#include "OnyxEngine/RHI/Software/SWShaderStage.h"
#endif

namespace OnyxEngine::RHI
{
#if defined(ONYX_BACKEND_OPENGL)
	using ShaderStage = GLShaderStage;
#else
	using ShaderStage = SWShaderStage;
#endif
}
