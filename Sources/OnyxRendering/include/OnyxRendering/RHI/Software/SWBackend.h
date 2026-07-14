#pragma once

#include <cstdint>
#include <vector>

#include <glm/mat4x4.hpp>

#include <ObsidianGL/CommandBuffer.h>
#include <ObsidianGL/PipelineState.h>

#include "OnyxRendering/RHI/Common/TBackend.h"
#include "OnyxRendering/Data/EngineUBO.h"

namespace ObsidianGL::Shading
{
	struct Shader;
}

namespace OnyxRendering::RHI
{
	struct SWBackendContext
	{
		ObsidianGL::CommandBuffer CommandBuffer;
		ObsidianGL::PipelineState PipelineState;

		OnyxRendering::Data::EngineUBO EngineUBO;

		const ObsidianGL::Shading::Shader* ActiveShader = nullptr;
		const void* ActiveUniforms = nullptr;
		uint32_t ActiveUniformSize = 0;

		std::vector<glm::mat4> Lights;

		uint32_t BoundTextures[16] = {};

		std::vector<std::vector<std::byte>> UniformArena;
		std::vector<std::vector<std::byte>> UBOArena;
		bool ArenaPendingClear = false;
	};

	using SWBackend = TBackend<EBackendType::ObsidianGL, SWBackendContext>;

	// Used so that texture.Bind(slot) works on the ObsidianGL backend, which records
	// commands instead of relying on implicit GL state. A resource handle needs this to reach the active command buffer.
	SWBackendContext* GetActiveSWContext();
}
