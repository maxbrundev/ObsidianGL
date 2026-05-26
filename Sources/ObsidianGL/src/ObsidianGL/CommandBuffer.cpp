#include "ObsidianGL/CommandBuffer.h"

#include <cstring>

namespace ObsidianGL
{
	void CommandBuffer::Begin()
	{
		m_commands.clear();
		m_recording = true;

		m_pipelineState = PipelineState{};
		m_fixedFunctionState = FixedFunctionState{};
		m_viewportX = 0;
		m_viewportY = 0;
		m_viewportWidth = 0;
		m_viewportHeight = 0;
		m_program = nullptr;
		std::memset(m_textures, 0, sizeof(m_textures));
		m_uniforms = UniformBlock{};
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

	void CommandBuffer::SetFixedFunction(const FixedFunctionState& p_fixedFunction)
	{
		if (m_recording)
		{
			m_fixedFunctionState = p_fixedFunction;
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

	void CommandBuffer::SetProgram(Programs::Program* p_program)
	{
		if (m_recording)
		{
			m_program = p_program;
		}
	}

	void CommandBuffer::SetTexture(uint8_t p_slot, uint32_t p_textureId)
	{
		if (m_recording && p_slot < OGL_MAX_TEXTURE_UNITS)
		{
			m_textures[p_slot] = p_textureId;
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

	void CommandBuffer::SetUniform(uint8_t p_slot, float p_value)
	{
		if (m_recording)
		{
			m_uniforms.Set(p_slot, p_value);
		}
	}

	void CommandBuffer::SetUniform(uint8_t p_slot, const glm::vec3& p_value)
	{
		if (m_recording)
		{
			m_uniforms.Set(p_slot, p_value);
		}
	}

	void CommandBuffer::SetUniform(uint8_t p_slot, const glm::vec4& p_value)
	{
		if (m_recording)
		{
			m_uniforms.Set(p_slot, p_value);
		}
	}

	void CommandBuffer::SetUniform(uint8_t p_slot, const glm::mat4& p_value)
	{
		if (m_recording)
		{
			m_uniforms.Set(p_slot, p_value);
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

		command.ActiveProgram = m_program;

		std::memcpy(command.Textures, m_textures, sizeof(m_textures));
		command.Uniforms = m_uniforms;

		command.Target = m_renderTarget;

		command.FixedFunctionState = m_fixedFunctionState;

		return command;
	}
}