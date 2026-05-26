#pragma once

#include <cstdint>
#include <string>
#include <unordered_map>

#include "OnyxEngine/RHI/Common/TFramebuffer.h"
#include "OnyxEngine/RHI/OpenGL/GLTexture.h"
#include "OnyxEngine/RHI/OpenGL/GLRenderbuffer.h"

namespace OnyxEngine::RHI
{
	struct GLFramebufferContext
	{
		uint32_t ID = 0;
		bool IsValidated = false;
		std::string DebugName;

		std::unordered_map<uint32_t, TFramebufferAttachment<EBackendType::OpenGL, GLTextureContext, GLTextureHandleContext, GLRenderbufferContext>> Attachments;
	};

	using GLFramebuffer = TFramebuffer<EBackendType::OpenGL, GLFramebufferContext, GLTextureContext, GLTextureHandleContext, GLRenderbufferContext>;
}
