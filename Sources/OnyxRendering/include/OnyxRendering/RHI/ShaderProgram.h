#pragma once

#include "OnyxRendering/RHI/Backend.h"

#if defined(ONYX_BACKEND_OPENGL)
	#include "OnyxRendering/RHI/OpenGL/GLShaderProgram.h"
#else
	#include "OnyxRendering/RHI/Software/SWShaderProgram.h"
#endif

namespace OnyxRendering::RHI
{
#if defined(ONYX_BACKEND_OPENGL)
	using ShaderProgram = GLShaderProgram;
#else
	using ShaderProgram = SWShaderProgram;
#endif
}
