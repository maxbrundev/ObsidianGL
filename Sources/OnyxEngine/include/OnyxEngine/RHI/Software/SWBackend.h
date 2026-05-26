#pragma once

#include <cstdint>

#include <ObsidianGL/CommandBuffer.h>
#include <ObsidianGL/PipelineState.h>

#include "OnyxEngine/RHI/Common/TBackend.h"

namespace OnyxEngine::RHI
{
	struct SWBackendContext
	{
		ObsidianGL::CommandBuffer CommandBuffer;
		ObsidianGL::PipelineState PipelineState;
	};

	using SWBackend = TBackend<EBackendType::ObsidianGL, SWBackendContext>;

	// Used so that texture.Bind(slot) works on the ObsidianGL backend, which records
	// commands instead of relying on implicit GL state. A resource handle needs this to reach the active command buffer.
	SWBackendContext* GetActiveSWContext();
}
