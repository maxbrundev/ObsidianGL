#pragma once

#include <cstdint>
#include <vector>

#include <glm/mat4x4.hpp>
#include <glm/vec3.hpp>
#include <glm/vec4.hpp>

#include "ObsidianGL/API/Export.h"
#include "ObsidianGL/Defines/Defines.h"
#include "ObsidianGL/DrawCommand.h"
#include "ObsidianGL/ECommandType.h"
#include "ObsidianGL/FixedFunctionState.h"
#include "ObsidianGL/PipelineState.h"
#include "ObsidianGL/RecordedCommand.h"
#include "ObsidianGL/UniformBlock.h"

namespace ObsidianGL::Programs
{
	class Program;
}

namespace ObsidianGL
{
	class OBSIDIANGL_API CommandBuffer
	{
	public:
		CommandBuffer() = default;

		void Begin();
		void End();

		void SetPipeline(const PipelineState& p_pipeline);
		void SetFixedFunction(const FixedFunctionState& p_fixedFunction);
		void SetViewport(int32_t p_x, int32_t p_y, uint32_t p_width, uint32_t p_height);
		void SetProgram(Programs::Program* p_program);
		void SetTexture(uint8_t p_slot, uint32_t p_textureId);
		void SetVertexBuffer(uint32_t p_buffer);
		void SetIndexBuffer(uint32_t p_buffer);
		void SetRenderTarget(uint32_t p_target);

		void SetUniform(uint8_t p_slot, float p_value);
		void SetUniform(uint8_t p_slot, const glm::vec3& p_value);
		void SetUniform(uint8_t p_slot, const glm::vec4& p_value);
		void SetUniform(uint8_t p_slot, const glm::mat4& p_value);

		void ClearColor(float p_r, float p_g, float p_b, float p_a);
		void Clear(uint8_t p_flags);

		void Draw(uint16_t p_mode, uint32_t p_vertexOffset, uint32_t p_vertexCount);
		void DrawIndexed(uint16_t p_mode, uint32_t p_indexCount);

		const std::vector<RecordedCommand>& GetCommands() const { return m_commands; }

	private:
		DrawCommand BakeDrawCommand(uint16_t p_mode) const;

	private:
		std::vector<RecordedCommand> m_commands;
		PipelineState m_pipelineState;
		FixedFunctionState m_fixedFunctionState;
		UniformBlock m_uniforms;
		Programs::Program* m_program = nullptr;
		uint32_t m_textures[OGL_MAX_TEXTURE_UNITS] = {};
		uint32_t m_viewportWidth = 0;
		uint32_t m_viewportHeight = 0;
		uint32_t m_vertexBuffer = 0;
		uint32_t m_indexBuffer = 0;
		uint32_t m_renderTarget = 0;
		int32_t m_viewportX = 0;
		int32_t m_viewportY = 0;
		bool m_recording = false;
	};
}