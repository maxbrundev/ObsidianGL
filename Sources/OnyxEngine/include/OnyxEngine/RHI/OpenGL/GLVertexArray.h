#pragma once

#include <cstdint>

#include "OnyxEngine/RHI/Common/TVertexArray.h"
#include "OnyxEngine/RHI/OpenGL/GLVertexBuffer.h"
#include "OnyxEngine/RHI/OpenGL/GLIndexBuffer.h"

namespace OnyxEngine::RHI
{
	struct GLVertexArrayContext
	{
		uint32_t ID = 0;
		uint32_t AttributeCount = 0;
	};

	using GLVertexArray = TVertexArray<EBackendType::OpenGL, GLVertexArrayContext, GLVertexBufferContext, GLIndexBufferContext, GLBufferContext>;
}
