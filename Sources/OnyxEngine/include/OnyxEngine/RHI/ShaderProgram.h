#pragma once

#include "OnyxEngine/RHI/Backend.h"

#if defined(ONYX_BACKEND_OPENGL)
	#include "OnyxEngine/RHI/OpenGL/GLShaderProgram.h"
#else
	#include "OnyxEngine/RHI/Software/SWShaderProgram.h"
#endif

namespace OnyxEngine::RHI
{
#if defined(ONYX_BACKEND_OPENGL)
	using ShaderProgram = GLShaderProgram;
#else
	using ShaderProgram = SWShaderProgram;
#endif
}
