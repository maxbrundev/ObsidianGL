#pragma once

#include "OnyxRendering/RHI/Backend.h"

#if defined(ONYX_BACKEND_OPENGL)
	#include "OnyxRendering/RHI/OpenGL/GLTextureHandle.h"
#else
	#include "OnyxRendering/RHI/Software/SWTextureHandle.h"
#endif

namespace OnyxRendering::RHI
{
#if defined(ONYX_BACKEND_OPENGL)
	using TextureHandle = GLTextureHandle;
#else
	using TextureHandle = SWTextureHandle;
#endif
}
