#pragma once

#include <cstdint>
#include <vector>

#include "ObsidianGL/API/Export.h"
#include "ObsidianGL/Defines/Defines.h"
#include "ObsidianGL/DrawCommand.h"
#include "ObsidianGL/ECommandType.h"
#include "ObsidianGL/PipelineState.h"
#include "ObsidianGL/RecordedCommand.h"

namespace ObsidianGL::Shading
{
	struct Shader;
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
		void SetViewport(int32_t p_x, int32_t p_y, uint32_t p_width, uint32_t p_height);
		void SetShader(const Shading::Shader* p_shader);
		void SetUniforms(const void* p_uniforms);
		void SetUBO(const void* p_ubo);
		void SetSSBO(const void* p_ssbo, uint32_t p_count);
		void SetVertexBuffer(uint32_t p_buffer);
		void SetIndexBuffer(uint32_t p_buffer);
		void SetRenderTarget(uint32_t p_target);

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
		const Shading::Shader* m_shader = nullptr;
		const void* m_uniforms = nullptr;
		const void* m_ubo = nullptr;
		const void* m_ssbo = nullptr;
		uint32_t m_ssboCount = 0;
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
