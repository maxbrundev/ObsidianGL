#include <cstddef>

#include <ObsidianGL/ObsidianGL.h>
#include <ObsidianGL/Defines/Defines.h>

#include "OnyxRendering/RHI/Software/SWBackend.h"
#include "OnyxRendering/ObsidianGLBindings.h"
#include "OnyxRendering/Utils/Enum.h"

namespace
{
	OnyxRendering::RHI::SWBackendContext* ActiveContext = nullptr;

	void BakeDrawState(OnyxRendering::RHI::SWBackendContext& p_context)
	{
		if (p_context.ArenaPendingClear)
		{
			p_context.UniformArena.clear();
			p_context.UBOArena.clear();
			p_context.ArenaPendingClear = false;
		}

		const std::byte* uboSource = reinterpret_cast<const std::byte*>(&p_context.EngineUBO);
		p_context.UBOArena.emplace_back(uboSource, uboSource + sizeof(OnyxRendering::Data::EngineUBO));
		const void* uboPointer = p_context.UBOArena.back().data();

		const void* uniformsPointer = nullptr;

		if (p_context.ActiveUniforms && p_context.ActiveUniformSize > 0)
		{
			const std::byte* uniformSource = reinterpret_cast<const std::byte*>(p_context.ActiveUniforms);
			p_context.UniformArena.emplace_back(uniformSource, uniformSource + p_context.ActiveUniformSize);
			uniformsPointer = p_context.UniformArena.back().data();
		}

		p_context.CommandBuffer.SetShader(p_context.ActiveShader);
		p_context.CommandBuffer.SetUniforms(uniformsPointer);
		p_context.CommandBuffer.SetUBO(uboPointer);
		p_context.CommandBuffer.SetSSBO(p_context.Lights.empty() ? nullptr : p_context.Lights.data(), static_cast<uint32_t>(p_context.Lights.size()));
	}
}

OnyxRendering::RHI::SWBackendContext* OnyxRendering::RHI::GetActiveSWContext()
{
	return ActiveContext;
}

template<>
OnyxRendering::RHI::SWBackend::~TBackend()
{
	m_context.CommandBuffer.End();
	ActiveContext = nullptr;
}

template<>
OnyxRendering::Data::PipelineState OnyxRendering::RHI::SWBackend::Init(bool p_debug)
{
	m_context.PipelineState = ObsidianGL::PipelineState{};
	m_context.CommandBuffer.Begin();
	ActiveContext = &m_context;

	return OnyxRendering::Data::PipelineState{};
}

template<>
void OnyxRendering::RHI::SWBackend::OnFrameCompleted()
{
	m_context.CommandBuffer.End();
	ObsidianGL::Submit(m_context.CommandBuffer);
	m_context.CommandBuffer.Begin();

	m_context.ArenaPendingClear = true;
}

template<>
void OnyxRendering::RHI::SWBackend::Clear(bool p_colorBuffer, bool p_depthBuffer, bool p_stencilBuffer)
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
void OnyxRendering::RHI::SWBackend::ReadPixels(uint32_t p_x, uint32_t p_y, uint32_t p_width, uint32_t p_height, OnyxRendering::Settings::EPixelDataFormat p_format, OnyxRendering::Settings::EPixelDataType p_type, void* p_data)
{
}

template<>
void OnyxRendering::RHI::SWBackend::SetClearColor(float p_red, float p_green, float p_blue, float p_alpha)
{
	m_context.CommandBuffer.ClearColor(p_red, p_green, p_blue, p_alpha);
}

template<>
void OnyxRendering::RHI::SWBackend::SetViewport(uint32_t p_x, uint32_t p_y, uint32_t p_width, uint32_t p_height)
{
	m_context.CommandBuffer.SetViewport(static_cast<int32_t>(p_x), static_cast<int32_t>(p_y), p_width, p_height);
}

template<>
void OnyxRendering::RHI::SWBackend::DrawElements(OnyxRendering::Settings::EPrimitiveMode p_mode, uint32_t p_indexCount)
{
	m_context.CommandBuffer.SetPipeline(m_context.PipelineState);
	BakeDrawState(m_context);
	m_context.CommandBuffer.DrawIndexed(GetEnumValue<uint16_t>(p_mode), p_indexCount);
}

template<>
void OnyxRendering::RHI::SWBackend::DrawElementsInstanced(OnyxRendering::Settings::EPrimitiveMode p_mode, uint32_t p_indexCount, uint32_t p_instances)
{
	m_context.CommandBuffer.SetPipeline(m_context.PipelineState);

	for (uint32_t instance = 0; instance < p_instances; ++instance)
	{
		BakeDrawState(m_context);
		m_context.CommandBuffer.DrawIndexed(GetEnumValue<uint16_t>(p_mode), p_indexCount);
	}
}

template<>
void OnyxRendering::RHI::SWBackend::DrawArrays(OnyxRendering::Settings::EPrimitiveMode p_mode, uint32_t p_vertexCount)
{
	m_context.CommandBuffer.SetPipeline(m_context.PipelineState);
	BakeDrawState(m_context);
	m_context.CommandBuffer.Draw(GetEnumValue<uint16_t>(p_mode), 0, p_vertexCount);
}

template<>
void OnyxRendering::RHI::SWBackend::DrawArraysInstanced(OnyxRendering::Settings::EPrimitiveMode p_mode, uint32_t p_vertexCount, uint32_t p_instances)
{
	m_context.CommandBuffer.SetPipeline(m_context.PipelineState);

	for (uint32_t instance = 0; instance < p_instances; ++instance)
	{
		BakeDrawState(m_context);
		m_context.CommandBuffer.Draw(GetEnumValue<uint16_t>(p_mode), 0, p_vertexCount);
	}
}

template<>
void OnyxRendering::RHI::SWBackend::SetRasterizationMode(OnyxRendering::Settings::ERasterizationMode p_mode)
{
	const uint16_t polygonMode = GetEnumValue<uint16_t>(p_mode);
	m_context.PipelineState.PolygonModeFront = polygonMode;
	m_context.PipelineState.PolygonModeBack = polygonMode;
}

template<>
void OnyxRendering::RHI::SWBackend::SetRasterizationLinesWidth(float p_width)
{
	m_context.PipelineState.LineWidth = p_width;
}

template<>
void OnyxRendering::RHI::SWBackend::SetPointSize(float p_size)
{
	m_context.PipelineState.PointSize = p_size;
}

template<>
void OnyxRendering::RHI::SWBackend::SetCapability(OnyxRendering::Settings::ERenderingCapability p_capability, bool p_enable)
{
	switch (p_capability)
	{
	case OnyxRendering::Settings::ERenderingCapability::ALPHA_TEST: m_context.PipelineState.AlphaTestEnabled = p_enable; break;
	case OnyxRendering::Settings::ERenderingCapability::BLEND: m_context.PipelineState.Blend = p_enable; break;
	case OnyxRendering::Settings::ERenderingCapability::CULL_FACE: m_context.PipelineState.CullEnabled = p_enable; break;
	case OnyxRendering::Settings::ERenderingCapability::DEPTH_TEST: m_context.PipelineState.DepthTest = p_enable; break;
	case OnyxRendering::Settings::ERenderingCapability::DITHER: break;
	case OnyxRendering::Settings::ERenderingCapability::MULTISAMPLE: break;
	case OnyxRendering::Settings::ERenderingCapability::POLYGON_OFFSET_FILL: break;
	case OnyxRendering::Settings::ERenderingCapability::SAMPLE_ALPHA_TO_COVERAGE: break;
	case OnyxRendering::Settings::ERenderingCapability::SAMPLE_COVERAGE: break;
	case OnyxRendering::Settings::ERenderingCapability::SCISSOR_TEST: break;
	case OnyxRendering::Settings::ERenderingCapability::STENCIL_TEST: break;
	}
}

template<>
bool OnyxRendering::RHI::SWBackend::GetCapability(OnyxRendering::Settings::ERenderingCapability p_capability) const
{
	switch (p_capability)
	{
	case OnyxRendering::Settings::ERenderingCapability::ALPHA_TEST: return m_context.PipelineState.AlphaTestEnabled;
	case OnyxRendering::Settings::ERenderingCapability::BLEND: return m_context.PipelineState.Blend;
	case OnyxRendering::Settings::ERenderingCapability::CULL_FACE: return m_context.PipelineState.CullEnabled;
	case OnyxRendering::Settings::ERenderingCapability::DEPTH_TEST: return m_context.PipelineState.DepthTest;
	case OnyxRendering::Settings::ERenderingCapability::DITHER: return false;
	case OnyxRendering::Settings::ERenderingCapability::MULTISAMPLE: return false;
	case OnyxRendering::Settings::ERenderingCapability::POLYGON_OFFSET_FILL: return false;
	case OnyxRendering::Settings::ERenderingCapability::SAMPLE_ALPHA_TO_COVERAGE: return false;
	case OnyxRendering::Settings::ERenderingCapability::SAMPLE_COVERAGE: return false;
	case OnyxRendering::Settings::ERenderingCapability::SCISSOR_TEST: return false;
	case OnyxRendering::Settings::ERenderingCapability::STENCIL_TEST: return false;
	}

	return false;
}

template<>
void OnyxRendering::RHI::SWBackend::SetDepthAlgorithm(OnyxRendering::Settings::EComparaisonAlgorithm p_algorithm)
{
	m_context.PipelineState.DepthFunc = GetEnumValue<uint16_t>(p_algorithm);
}

template<>
void OnyxRendering::RHI::SWBackend::SetDepthWriting(bool p_enable)
{
	m_context.PipelineState.DepthWrite = p_enable;
}

template<>
void OnyxRendering::RHI::SWBackend::SetAlphaAlgorithm(OnyxRendering::Settings::EComparaisonAlgorithm p_algorithm, float p_reference)
{
	m_context.PipelineState.AlphaFunc = GetEnumValue<uint16_t>(p_algorithm);
	m_context.PipelineState.AlphaRef = p_reference;
}

template<>
void OnyxRendering::RHI::SWBackend::SetStencilAlgorithm(OnyxRendering::Settings::EComparaisonAlgorithm p_algorithm, int32_t p_reference, uint32_t p_mask)
{
}

template<>
void OnyxRendering::RHI::SWBackend::SetStencilMask(uint32_t p_mask)
{
}

template<>
void OnyxRendering::RHI::SWBackend::SetStencilOperations(OnyxRendering::Settings::EOperation p_stencilFail, OnyxRendering::Settings::EOperation p_depthFail, OnyxRendering::Settings::EOperation p_bothPass)
{
}

template<>
void OnyxRendering::RHI::SWBackend::SetColorWriting(bool p_enableRed, bool p_enableGreen, bool p_enableBlue, bool p_enableAlpha)
{
	m_context.PipelineState.ColorMaskR = p_enableRed;
	m_context.PipelineState.ColorMaskG = p_enableGreen;
	m_context.PipelineState.ColorMaskB = p_enableBlue;
	m_context.PipelineState.ColorMaskA = p_enableAlpha;
}

template<>
void OnyxRendering::RHI::SWBackend::SetBlendingFunction(OnyxRendering::Settings::EBlendingFactor p_sourceFactor, OnyxRendering::Settings::EBlendingFactor p_destinationFactor)
{
	m_context.PipelineState.BlendSource = GetEnumValue<uint16_t>(p_sourceFactor);
	m_context.PipelineState.BlendDestination = GetEnumValue<uint16_t>(p_destinationFactor);
}

template<>
void OnyxRendering::RHI::SWBackend::SetBlendingEquation(OnyxRendering::Settings::EBlendingEquation p_equation)
{
}

template<>
void OnyxRendering::RHI::SWBackend::SetCullFace(OnyxRendering::Settings::ECullFace p_cullFace)
{
	m_context.PipelineState.CullFace = GetEnumValue<uint16_t>(p_cullFace);
}

template<>
void OnyxRendering::RHI::SWBackend::SetFrontFace(OnyxRendering::Settings::EFrontFace p_frontFace)
{
	m_context.PipelineState.FrontFace = GetEnumValue<uint16_t>(p_frontFace);
}

template<>
void OnyxRendering::RHI::SWBackend::SetShader(uint32_t p_programId)
{
	if (p_programId == 0)
	{
		m_context.ActiveShader = nullptr;
		m_context.ActiveUniforms = nullptr;
		m_context.ActiveUniformSize = 0;
	}
}

template<>
void OnyxRendering::RHI::SWBackend::SetVertexBuffer(uint32_t p_buffer)
{
	m_context.CommandBuffer.SetVertexBuffer(p_buffer);
}

template<>
void OnyxRendering::RHI::SWBackend::SetIndexBuffer(uint32_t p_buffer)
{
	m_context.CommandBuffer.SetIndexBuffer(p_buffer);
}

template<>
void OnyxRendering::RHI::SWBackend::SetUniform(uint8_t p_slot, int p_value)
{
}

template<>
void OnyxRendering::RHI::SWBackend::SetUniform(uint8_t p_slot, float p_value)
{
}

template<>
void OnyxRendering::RHI::SWBackend::SetUniform(uint8_t p_slot, const glm::vec2& p_value)
{
}

template<>
void OnyxRendering::RHI::SWBackend::SetUniform(uint8_t p_slot, const glm::vec3& p_value)
{
}

template<>
void OnyxRendering::RHI::SWBackend::SetUniform(uint8_t p_slot, const glm::vec4& p_value)
{
}

template<>
void OnyxRendering::RHI::SWBackend::SetUniform(uint8_t p_slot, const glm::mat4& p_value)
{
	m_context.EngineUBO.Model = p_value;
}

template<>
std::string OnyxRendering::RHI::SWBackend::GetVendor()
{
	return "ObsidianGL";
}

template<>
std::string OnyxRendering::RHI::SWBackend::GetHardware()
{
	return "CPU Software Rasterizer";
}

template<>
std::string OnyxRendering::RHI::SWBackend::GetVersion()
{
	return "1.0";
}

template<>
std::string OnyxRendering::RHI::SWBackend::GetShadingLanguageVersion()
{
	return "N/A";
}
