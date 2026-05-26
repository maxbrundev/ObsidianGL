#include <ObsidianGL/ObsidianGL.h>
#include <ObsidianGL/Defines/Defines.h>

#include "OnyxEngine/RHI/Software/SWBackend.h"
#include "OnyxEngine/Rendering/ObsidianGLBindings.h"
#include "OnyxEngine/Tools/Utils/Enum.h"

namespace
{
	OnyxEngine::RHI::SWBackendContext* ActiveContext = nullptr;
}

OnyxEngine::RHI::SWBackendContext* OnyxEngine::RHI::GetActiveSWContext()
{
	return ActiveContext;
}

template<>
OnyxEngine::RHI::SWBackend::~TBackend()
{
	m_context.CommandBuffer.End();
	ActiveContext = nullptr;
}

template<>
OnyxEngine::Rendering::Data::PipelineState OnyxEngine::RHI::SWBackend::Init(bool p_debug)
{
	m_context.PipelineState = ObsidianGL::PipelineState{};
	m_context.CommandBuffer.Begin();
	ActiveContext = &m_context;

	return Rendering::Data::PipelineState{};
}

template<>
void OnyxEngine::RHI::SWBackend::OnFrameCompleted()
{
	m_context.CommandBuffer.End();
	ObsidianGL::Submit(m_context.CommandBuffer);
	m_context.CommandBuffer.Begin();
}

template<>
void OnyxEngine::RHI::SWBackend::Clear(bool p_colorBuffer, bool p_depthBuffer, bool p_stencilBuffer)
{
	uint8_t flags = 0;

	if (p_colorBuffer)
	{
		flags |= OGL_COLOR_BUFFER_BIT;
	}

	if (p_depthBuffer)
	{
		flags |= OGL_DEPTH_BUFFER_BIT;
	}
	
	if (flags)
	{
		m_context.CommandBuffer.Clear(flags);
	}
}

template<>
void OnyxEngine::RHI::SWBackend::ReadPixels(uint32_t p_x, uint32_t p_y, uint32_t p_width, uint32_t p_height, Rendering::Settings::EPixelDataFormat p_format, Rendering::Settings::EPixelDataType p_type, void* p_data)
{
}

template<>
void OnyxEngine::RHI::SWBackend::SetClearColor(float p_red, float p_green, float p_blue, float p_alpha)
{
	m_context.CommandBuffer.ClearColor(p_red, p_green, p_blue, p_alpha);
}

template<>
void OnyxEngine::RHI::SWBackend::SetViewport(uint32_t p_x, uint32_t p_y, uint32_t p_width, uint32_t p_height)
{
	m_context.CommandBuffer.SetViewport(static_cast<int32_t>(p_x), static_cast<int32_t>(p_y), p_width, p_height);
}

template<>
void OnyxEngine::RHI::SWBackend::DrawElements(Rendering::Settings::EPrimitiveMode p_mode, uint32_t p_indexCount)
{
	m_context.CommandBuffer.SetPipeline(m_context.PipelineState);
	m_context.CommandBuffer.DrawIndexed(GetEnumValue<uint16_t>(p_mode), p_indexCount);
}

template<>
void OnyxEngine::RHI::SWBackend::DrawElementsInstanced(Rendering::Settings::EPrimitiveMode p_mode, uint32_t p_indexCount, uint32_t p_instances)
{
	m_context.CommandBuffer.SetPipeline(m_context.PipelineState);

	for (uint32_t instance = 0; instance < p_instances; ++instance)
	{
		m_context.CommandBuffer.DrawIndexed(GetEnumValue<uint16_t>(p_mode), p_indexCount);
	}
}

template<>
void OnyxEngine::RHI::SWBackend::DrawArrays(Rendering::Settings::EPrimitiveMode p_mode, uint32_t p_vertexCount)
{
	m_context.CommandBuffer.SetPipeline(m_context.PipelineState);
	m_context.CommandBuffer.Draw(GetEnumValue<uint16_t>(p_mode), 0, p_vertexCount);
}

template<>
void OnyxEngine::RHI::SWBackend::DrawArraysInstanced(Rendering::Settings::EPrimitiveMode p_mode, uint32_t p_vertexCount, uint32_t p_instances)
{
	m_context.CommandBuffer.SetPipeline(m_context.PipelineState);

	for (uint32_t instance = 0; instance < p_instances; ++instance)
	{
		m_context.CommandBuffer.Draw(GetEnumValue<uint16_t>(p_mode), 0, p_vertexCount);
	}
}

template<>
void OnyxEngine::RHI::SWBackend::SetRasterizationMode(Rendering::Settings::ERasterizationMode p_mode)
{
	const uint16_t polygonMode = GetEnumValue<uint16_t>(p_mode);
	m_context.PipelineState.PolygonModeFront = polygonMode;
	m_context.PipelineState.PolygonModeBack = polygonMode;
}

template<>
void OnyxEngine::RHI::SWBackend::SetRasterizationLinesWidth(float p_width)
{
	m_context.PipelineState.LineWidth = p_width;
}

template<>
void OnyxEngine::RHI::SWBackend::SetPointSize(float p_size)
{
	m_context.PipelineState.PointSize = p_size;
}

template<>
void OnyxEngine::RHI::SWBackend::SetCapability(Rendering::Settings::ERenderingCapability p_capability, bool p_enable)
{
	switch (p_capability)
	{
	case Rendering::Settings::ERenderingCapability::ALPHA_TEST: m_context.PipelineState.AlphaTestEnabled = p_enable; break;
	case Rendering::Settings::ERenderingCapability::BLEND: m_context.PipelineState.Blend = p_enable; break;
	case Rendering::Settings::ERenderingCapability::CULL_FACE: m_context.PipelineState.CullEnabled = p_enable; break;
	case Rendering::Settings::ERenderingCapability::DEPTH_TEST: m_context.PipelineState.DepthTest = p_enable; break;
	case Rendering::Settings::ERenderingCapability::DITHER: break;
	case Rendering::Settings::ERenderingCapability::MULTISAMPLE: break;
	case Rendering::Settings::ERenderingCapability::POLYGON_OFFSET_FILL: break;
	case Rendering::Settings::ERenderingCapability::SAMPLE_ALPHA_TO_COVERAGE: break;
	case Rendering::Settings::ERenderingCapability::SAMPLE_COVERAGE: break;
	case Rendering::Settings::ERenderingCapability::SCISSOR_TEST: break;
	case Rendering::Settings::ERenderingCapability::STENCIL_TEST: break;
	}
}

template<>
bool OnyxEngine::RHI::SWBackend::GetCapability(Rendering::Settings::ERenderingCapability p_capability) const
{
	switch (p_capability)
	{
	case Rendering::Settings::ERenderingCapability::ALPHA_TEST: return m_context.PipelineState.AlphaTestEnabled;
	case Rendering::Settings::ERenderingCapability::BLEND: return m_context.PipelineState.Blend;
	case Rendering::Settings::ERenderingCapability::CULL_FACE: return m_context.PipelineState.CullEnabled;
	case Rendering::Settings::ERenderingCapability::DEPTH_TEST: return m_context.PipelineState.DepthTest;
	case Rendering::Settings::ERenderingCapability::DITHER: return false;
	case Rendering::Settings::ERenderingCapability::MULTISAMPLE: return false;
	case Rendering::Settings::ERenderingCapability::POLYGON_OFFSET_FILL: return false;
	case Rendering::Settings::ERenderingCapability::SAMPLE_ALPHA_TO_COVERAGE: return false;
	case Rendering::Settings::ERenderingCapability::SAMPLE_COVERAGE: return false;
	case Rendering::Settings::ERenderingCapability::SCISSOR_TEST: return false;
	case Rendering::Settings::ERenderingCapability::STENCIL_TEST: return false;
	}

	return false;
}

template<>
void OnyxEngine::RHI::SWBackend::SetDepthAlgorithm(Rendering::Settings::EComparaisonAlgorithm p_algorithm)
{
	m_context.PipelineState.DepthFunc = GetEnumValue<uint16_t>(p_algorithm);
}

template<>
void OnyxEngine::RHI::SWBackend::SetDepthWriting(bool p_enable)
{
	m_context.PipelineState.DepthWrite = p_enable;
}

template<>
void OnyxEngine::RHI::SWBackend::SetAlphaAlgorithm(Rendering::Settings::EComparaisonAlgorithm p_algorithm, float p_reference)
{
	m_context.PipelineState.AlphaFunc = GetEnumValue<uint16_t>(p_algorithm);
	m_context.PipelineState.AlphaRef = p_reference;
}

template<>
void OnyxEngine::RHI::SWBackend::SetStencilAlgorithm(Rendering::Settings::EComparaisonAlgorithm p_algorithm, int32_t p_reference, uint32_t p_mask)
{
}

template<>
void OnyxEngine::RHI::SWBackend::SetStencilMask(uint32_t p_mask)
{
}

template<>
void OnyxEngine::RHI::SWBackend::SetStencilOperations(Rendering::Settings::EOperation p_stencilFail, Rendering::Settings::EOperation p_depthFail, Rendering::Settings::EOperation p_bothPass)
{
}

template<>
void OnyxEngine::RHI::SWBackend::SetColorWriting(bool p_enableRed, bool p_enableGreen, bool p_enableBlue, bool p_enableAlpha)
{
	m_context.PipelineState.ColorMaskR = p_enableRed;
	m_context.PipelineState.ColorMaskG = p_enableGreen;
	m_context.PipelineState.ColorMaskB = p_enableBlue;
	m_context.PipelineState.ColorMaskA = p_enableAlpha;
}

template<>
void OnyxEngine::RHI::SWBackend::SetBlendingFunction(Rendering::Settings::EBlendingFactor p_sourceFactor, Rendering::Settings::EBlendingFactor p_destinationFactor)
{
	m_context.PipelineState.BlendSource = GetEnumValue<uint16_t>(p_sourceFactor);
	m_context.PipelineState.BlendDestination = GetEnumValue<uint16_t>(p_destinationFactor);
}

template<>
void OnyxEngine::RHI::SWBackend::SetBlendingEquation(Rendering::Settings::EBlendingEquation p_equation)
{
}

template<>
void OnyxEngine::RHI::SWBackend::SetCullFace(Rendering::Settings::ECullFace p_cullFace)
{
	m_context.PipelineState.CullFace = GetEnumValue<uint16_t>(p_cullFace);
}

template<>
void OnyxEngine::RHI::SWBackend::SetFrontFace(Rendering::Settings::EFrontFace p_frontFace)
{
	m_context.PipelineState.FrontFace = GetEnumValue<uint16_t>(p_frontFace);
}

template<>
void OnyxEngine::RHI::SWBackend::SetShader(uint32_t p_programId)
{
}

template<>
void OnyxEngine::RHI::SWBackend::SetVertexBuffer(uint32_t p_buffer)
{
	m_context.CommandBuffer.SetVertexBuffer(p_buffer);
}

template<>
void OnyxEngine::RHI::SWBackend::SetIndexBuffer(uint32_t p_buffer)
{
	m_context.CommandBuffer.SetIndexBuffer(p_buffer);
}

template<>
void OnyxEngine::RHI::SWBackend::SetUniform(uint8_t p_slot, int p_value)
{
	m_context.CommandBuffer.SetUniform(p_slot, static_cast<float>(p_value));
}

template<>
void OnyxEngine::RHI::SWBackend::SetUniform(uint8_t p_slot, float p_value)
{
	m_context.CommandBuffer.SetUniform(p_slot, p_value);
}

template<>
void OnyxEngine::RHI::SWBackend::SetUniform(uint8_t p_slot, const glm::vec2& p_value)
{
	m_context.CommandBuffer.SetUniform(p_slot, glm::vec4(p_value, 0.0f, 0.0f));
}

template<>
void OnyxEngine::RHI::SWBackend::SetUniform(uint8_t p_slot, const glm::vec3& p_value)
{
	m_context.CommandBuffer.SetUniform(p_slot, p_value);
}

template<>
void OnyxEngine::RHI::SWBackend::SetUniform(uint8_t p_slot, const glm::vec4& p_value)
{
	m_context.CommandBuffer.SetUniform(p_slot, p_value);
}

template<>
void OnyxEngine::RHI::SWBackend::SetUniform(uint8_t p_slot, const glm::mat4& p_value)
{
	m_context.CommandBuffer.SetUniform(p_slot, p_value);
}

template<>
std::string OnyxEngine::RHI::SWBackend::GetVendor()
{
	return "ObsidianGL";
}

template<>
std::string OnyxEngine::RHI::SWBackend::GetHardware()
{
	return "CPU Software Rasterizer";
}

template<>
std::string OnyxEngine::RHI::SWBackend::GetVersion()
{
	return "1.0";
}

template<>
std::string OnyxEngine::RHI::SWBackend::GetShadingLanguageVersion()
{
	return "N/A";
}
