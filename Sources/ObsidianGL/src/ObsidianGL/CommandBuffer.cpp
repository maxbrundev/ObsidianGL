#include "ObsidianGL/CommandBuffer.h"

namespace ObsidianGL
{
	void CommandBuffer::Begin()
	{
		m_commands.clear();
		m_recording = true;

		m_pipelineState = PipelineState{};
		m_viewportX = 0;
		m_viewportY = 0;
		m_viewportWidth = 0;
		m_viewportHeight = 0;
		m_shader = nullptr;
		m_uniforms = nullptr;
		m_ubo = nullptr;
		m_ssbo = nullptr;
		m_ssboCount = 0;
		m_vertexBuffer = 0;
		m_indexBuffer = 0;
		m_renderTarget = 0;
	}

	void CommandBuffer::End()
	{
		m_recording = false;
	}

	void CommandBuffer::SetPipeline(const PipelineState& p_pipeline)
	{
		if (m_recording)
		{
			m_pipelineState = p_pipeline;
		}
	}

	void CommandBuffer::SetViewport(int32_t p_x, int32_t p_y, uint32_t p_width, uint32_t p_height)
	{
		if (!m_recording)
		{
			return;
		}

		m_viewportX = p_x;
		m_viewportY = p_y;
		m_viewportWidth = p_width;
		m_viewportHeight = p_height;
	}

	void CommandBuffer::SetShader(const Shading::Shader* p_shader)
	{
		if (m_recording)
		{
			m_shader = p_shader;
		}
	}

	void CommandBuffer::SetUniforms(const void* p_uniforms)
	{
		if (m_recording)
		{
			m_uniforms = p_uniforms;
		}
	}

	void CommandBuffer::SetUBO(const void* p_ubo)
	{
		if (m_recording)
		{
			m_ubo = p_ubo;
		}
	}

	void CommandBuffer::SetSSBO(const void* p_ssbo, uint32_t p_count)
	{
		if (m_recording)
		{
			m_ssbo = p_ssbo;
			m_ssboCount = p_count;
		}
	}

	void CommandBuffer::SetVertexBuffer(uint32_t p_buffer)
	{
		if (m_recording)
		{
			m_vertexBuffer = p_buffer;
		}
	}

	void CommandBuffer::SetIndexBuffer(uint32_t p_buffer)
	{
		if (m_recording)
		{
			m_indexBuffer = p_buffer;
		}
	}

	void CommandBuffer::SetRenderTarget(uint32_t p_target)
	{
		if (m_recording)
		{
			m_renderTarget = p_target;
		}
	}

	void CommandBuffer::ClearColor(float p_r, float p_g, float p_b, float p_a)
	{
		if (!m_recording)
		{
			return;
		}

		RecordedCommand record{};

		record.Type = ECommandType::SET_CLEAR_COLOR;
		record.ClearR = p_r;
		record.ClearG = p_g;
		record.ClearB = p_b;
		record.ClearA = p_a;

		m_commands.push_back(record);
	}

	void CommandBuffer::Clear(uint8_t p_flags)
	{
		if (!m_recording)
		{
			return;
		}

		RecordedCommand record{};

		record.Type = ECommandType::CLEAR;
		record.ClearFlags = p_flags;

		m_commands.push_back(record);
	}

	void CommandBuffer::Draw(uint16_t p_mode, uint32_t p_vertexOffset, uint32_t p_vertexCount)
	{
		if (!m_recording || p_vertexCount == 0)
		{
			return;
		}

		RecordedCommand record{};

		record.Type = ECommandType::DRAW_BUFFER;
		record.Command = BakeDrawCommand(p_mode);
		record.Command.VertexBuffer = m_vertexBuffer;
		record.Command.VertexOffset = p_vertexOffset;
		record.Command.VertexCount = p_vertexCount;

		m_commands.push_back(record);
	}

	void CommandBuffer::DrawIndexed(uint16_t p_mode, uint32_t p_indexCount)
	{
		if (!m_recording || p_indexCount == 0)
		{
			return;
		}

		RecordedCommand record{};

		record.Type = ECommandType::DRAW_INDEXED;
		record.Command = BakeDrawCommand(p_mode);
		record.Command.VertexBuffer = m_vertexBuffer;
		record.Command.IndexBuffer = m_indexBuffer;
		record.Command.IndexCount = p_indexCount;

		m_commands.push_back(record);
	}

	DrawCommand CommandBuffer::BakeDrawCommand(uint16_t p_mode) const
	{
		DrawCommand command;

		command.Mode = p_mode;

		command.DepthTest = m_pipelineState.DepthTest;
		command.DepthWrite = m_pipelineState.DepthWrite;
		command.DepthFunc = m_pipelineState.DepthFunc;
		command.CullEnabled = m_pipelineState.CullEnabled;
		command.CullFace = m_pipelineState.CullFace;
		command.FrontFace = m_pipelineState.FrontFace;
		command.Blend = m_pipelineState.Blend;
		command.BlendSource = m_pipelineState.BlendSource;
		command.BlendDestination = m_pipelineState.BlendDestination;
		command.AlphaTestEnabled = m_pipelineState.AlphaTestEnabled;
		command.AlphaFunc = m_pipelineState.AlphaFunc;
		command.AlphaRef = m_pipelineState.AlphaRef;
		command.ColorMaskR = m_pipelineState.ColorMaskR;
		command.ColorMaskG = m_pipelineState.ColorMaskG;
		command.ColorMaskB = m_pipelineState.ColorMaskB;
		command.ColorMaskA = m_pipelineState.ColorMaskA;
		command.PolygonModeFront = m_pipelineState.PolygonModeFront;
		command.PolygonModeBack = m_pipelineState.PolygonModeBack;
		command.PointSize = m_pipelineState.PointSize;
		command.LineWidth = m_pipelineState.LineWidth;

		command.ViewportX = m_viewportX;
		command.ViewportY = m_viewportY;
		command.ViewportWidth = m_viewportWidth;
		command.ViewportHeight = m_viewportHeight;

		command.Shader = m_shader;
		command.Uniforms = m_uniforms;
		command.UBO = m_ubo;
		command.SSBO = m_ssbo;
		command.SSBOCount = m_ssboCount;

		command.Target = m_renderTarget;

		return command;
	}
}