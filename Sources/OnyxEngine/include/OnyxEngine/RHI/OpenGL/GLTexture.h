#pragma once

#include <string>

#include "OnyxEngine/RHI/Common/TTexture.h"
#include "OnyxEngine/RHI/OpenGL/GLTextureHandle.h"
#include "OnyxEngine/Rendering/Settings/TextureDescriptor.h"

namespace OnyxEngine::RHI
{
	struct GLTextureContext
	{
		Rendering::Settings::TextureDescriptor Descriptor;
		bool IsAllocated = false;
		std::string DebugName;
	};

	using GLTexture = TTexture<EBackendType::OpenGL, GLTextureContext, GLTextureHandleContext>;
}
