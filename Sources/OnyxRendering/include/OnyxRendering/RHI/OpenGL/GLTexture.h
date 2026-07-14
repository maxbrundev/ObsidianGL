#pragma once

#include <string>

#include "OnyxRendering/RHI/Common/TTexture.h"
#include "OnyxRendering/RHI/OpenGL/GLTextureHandle.h"
#include "OnyxRendering/Settings/TextureDescriptor.h"

namespace OnyxRendering::RHI
{
	struct GLTextureContext
	{
		OnyxRendering::Settings::TextureDescriptor Descriptor;
		bool IsAllocated = false;
		std::string DebugName;
	};

	using GLTexture = TTexture<EBackendType::OpenGL, GLTextureContext, GLTextureHandleContext>;
}
