#pragma once

#include <cstdint>

#include <glm/vec4.hpp>

#include "ObsidianGL/Defines/Defines.h"
#include "ObsidianGL/API/Export.h"
#include "ObsidianGL/PipelineVertex.h"
#include "ObsidianGL/UniformBlock.h"
#include "ObsidianGL/Programs/ShaderContext.h"

namespace ObsidianGL::Programs
{
	class OBSIDIANGL_API Program
	{
	public:
		virtual ~Program() = default;

		virtual glm::vec4 VertexShader(const PipelineVertex& p_vertex, const UniformBlock& p_uniforms, ShaderContext& p_context) = 0;

		virtual glm::vec4 FragmentShader(const UniformBlock& p_uniforms, ShaderContext& p_context) = 0;

		virtual uint8_t GetVaryingCount() const { return OGL_MAX_VARYING_SLOTS; }
	};
}
