#include "OnyxEngine/Rendering/Driver.h"

#include <ObsidianGL/FixedFunctionState.h>

#if !defined(ONYX_BACKEND_OPENGL)
#include <ObsidianGL/CommandBuffer.h>
#endif

#include "OnyxEngine/Debug/Logger.h"
#include "OnyxEngine/Resources/IMesh.h"

OnyxEngine::Rendering::Driver::Driver(const Settings::DriverSettings& p_driverSettings)
{
	m_pipelineState = m_backend.Init(p_driverSettings.DebugMode);

	m_defaultPipelineState = p_driverSettings.DefaultPipelineState;
	SetPipelineState(m_defaultPipelineState, true);

	m_vendor = m_backend.GetVendor();
	m_hardware = m_backend.GetHardware();
	m_version = m_backend.GetVersion();
	m_shadingLanguageVersion = m_backend.GetShadingLanguageVersion();

	ONYX_LOG_INFO("Graphics driver initialized:");
	ONYX_LOG_INFO("\tVendor => "          + m_vendor);
	ONYX_LOG_INFO("\tHardware => "        + m_hardware);
	ONYX_LOG_INFO("\tVersion => "         + m_version);
	ONYX_LOG_INFO("\tShading Language => " + m_shadingLanguageVersion);
}

OnyxEngine::Rendering::Driver::~Driver() = default;

void OnyxEngine::Rendering::Driver::OnFrameCompleted()
{
	m_backend.OnFrameCompleted();
	ResetPipelineState();
}

void OnyxEngine::Rendering::Driver::SetViewport(int32_t p_x, int32_t p_y, uint32_t p_width, uint32_t p_height)
{
	m_backend.SetViewport(static_cast<uint32_t>(p_x), static_cast<uint32_t>(p_y), p_width, p_height);
}

void OnyxEngine::Rendering::Driver::Clear(bool p_colorBuffer, bool p_depthBuffer, bool p_stencilBuffer, const glm::vec4& p_color)
{
	if (p_colorBuffer)
	{
		m_backend.SetClearColor(p_color.x, p_color.y, p_color.z, p_color.w);
	}

	auto pso = CreatePipelineState();

	if (p_stencilBuffer)
	{
		pso.StencilWriteMask = 0xFFu;
	}

	pso.ScissorTest = false;

	SetPipelineState(pso);

	m_backend.Clear(p_colorBuffer, p_depthBuffer, p_stencilBuffer);
}

void OnyxEngine::Rendering::Driver::ReadPixels(uint32_t p_x, uint32_t p_y, uint32_t p_width, uint32_t p_height, Settings::EPixelDataFormat p_format, Settings::EPixelDataType p_type, void* p_data)
{
	m_backend.ReadPixels(p_x, p_y, p_width, p_height, p_format, p_type, p_data);
}

void OnyxEngine::Rendering::Driver::SetShader(uint32_t p_programId)
{
	m_backend.SetShader(p_programId);
}

void OnyxEngine::Rendering::Driver::SetProgram(ObsidianGL::Programs::Program* p_program)
{
#if !defined(ONYX_BACKEND_OPENGL)
	m_backend.GetContext().CommandBuffer.SetProgram(p_program);
#endif
}

void OnyxEngine::Rendering::Driver::SetFixedFunction(const ObsidianGL::FixedFunctionState& p_state)
{
#if !defined(ONYX_BACKEND_OPENGL)
	m_backend.GetContext().CommandBuffer.SetFixedFunction(p_state);
#endif
}

void OnyxEngine::Rendering::Driver::SetUniform(uint8_t p_slot, int p_value) { m_backend.SetUniform(p_slot, p_value); }
void OnyxEngine::Rendering::Driver::SetUniform(uint8_t p_slot, float p_value) { m_backend.SetUniform(p_slot, p_value); }
void OnyxEngine::Rendering::Driver::SetUniform(uint8_t p_slot, const glm::vec2& p_value) { m_backend.SetUniform(p_slot, p_value); }
void OnyxEngine::Rendering::Driver::SetUniform(uint8_t p_slot, const glm::vec3& p_value) { m_backend.SetUniform(p_slot, p_value); }
void OnyxEngine::Rendering::Driver::SetUniform(uint8_t p_slot, const glm::vec4& p_value) { m_backend.SetUniform(p_slot, p_value); }
void OnyxEngine::Rendering::Driver::SetUniform(uint8_t p_slot, const glm::mat4& p_value) { m_backend.SetUniform(p_slot, p_value); }

void OnyxEngine::Rendering::Driver::Draw(
	Data::PipelineState p_pso,
	const Resources::IMesh& p_mesh,
	Settings::EPrimitiveMode p_primitiveMode,
	uint32_t p_instances
)
{
	if (p_instances > 0)
	{
		SetPipelineState(p_pso);

		p_mesh.Bind();

		m_backend.SetVertexBuffer(p_mesh.GetVertexBufferID());

		if (p_mesh.GetIndexCount() > 0)
		{
			m_backend.SetIndexBuffer(p_mesh.GetIndexBufferID());

			if (p_instances == 1)
			{
				m_backend.DrawElements(p_primitiveMode, p_mesh.GetIndexCount());
			}
			else
			{
				m_backend.DrawElementsInstanced(p_primitiveMode, p_mesh.GetIndexCount(), p_instances);
			}
		}
		else
		{
			if (p_instances == 1)
			{
				m_backend.DrawArrays(p_primitiveMode, p_mesh.GetVertexCount());
			}
			else
			{
				m_backend.DrawArraysInstanced(p_primitiveMode, p_mesh.GetVertexCount(), p_instances);
			}
		}

		p_mesh.Unbind();
	}
}

OnyxEngine::Rendering::Data::PipelineState OnyxEngine::Rendering::Driver::CreatePipelineState() const
{
	return m_defaultPipelineState;
}

void OnyxEngine::Rendering::Driver::ResetPipelineState()
{
	SetPipelineState(m_defaultPipelineState);
}

void OnyxEngine::Rendering::Driver::SetPipelineState(Data::PipelineState p_state, bool p_force)
{
	if (!p_force && p_state == m_pipelineState)
	{
		return;
	}

	auto& incoming = p_state;
	auto& current = m_pipelineState;

	if (p_force || incoming.RasterizationMode != current.RasterizationMode)
		m_backend.SetRasterizationMode(incoming.RasterizationMode);

	if (p_force || incoming.LineWidth != current.LineWidth)
		m_backend.SetRasterizationLinesWidth(incoming.LineWidth);

	if (p_force || incoming.ColorWritingMask != current.ColorWritingMask)
		m_backend.SetColorWriting(incoming.ColorWritingMask.R, incoming.ColorWritingMask.G, incoming.ColorWritingMask.B, incoming.ColorWritingMask.A);

	if (p_force || incoming.DepthWriting != current.DepthWriting)
		m_backend.SetDepthWriting(incoming.DepthWriting);

	if (p_force || incoming.Blending != current.Blending)
		m_backend.SetCapability(Settings::ERenderingCapability::BLEND, incoming.Blending);

	if (p_force || incoming.Culling != current.Culling)
		m_backend.SetCapability(Settings::ERenderingCapability::CULL_FACE, incoming.Culling);

	if (p_force || incoming.Dither != current.Dither)
		m_backend.SetCapability(Settings::ERenderingCapability::DITHER, incoming.Dither);

	if (p_force || incoming.PolygonOffsetFill != current.PolygonOffsetFill)
		m_backend.SetCapability(Settings::ERenderingCapability::POLYGON_OFFSET_FILL, incoming.PolygonOffsetFill);

	if (p_force || incoming.SampleAlphaToCoverage != current.SampleAlphaToCoverage)
		m_backend.SetCapability(Settings::ERenderingCapability::SAMPLE_ALPHA_TO_COVERAGE, incoming.SampleAlphaToCoverage);

	if (p_force || incoming.DepthTest != current.DepthTest)
		m_backend.SetCapability(Settings::ERenderingCapability::DEPTH_TEST, incoming.DepthTest);

	if (p_force || incoming.ScissorTest != current.ScissorTest)
		m_backend.SetCapability(Settings::ERenderingCapability::SCISSOR_TEST, incoming.ScissorTest);

	if (p_force || incoming.StencilTest != current.StencilTest)
		m_backend.SetCapability(Settings::ERenderingCapability::STENCIL_TEST, incoming.StencilTest);

	if (p_force || incoming.MultiSample != current.MultiSample)
		m_backend.SetCapability(Settings::ERenderingCapability::MULTISAMPLE, incoming.MultiSample);

	if (p_force ||
		incoming.StencilFuncOp != current.StencilFuncOp ||
		incoming.StencilFuncRef != current.StencilFuncRef ||
		incoming.StencilFuncMask != current.StencilFuncMask)
	{
		m_backend.SetStencilAlgorithm(incoming.StencilFuncOp, incoming.StencilFuncRef, incoming.StencilFuncMask);
	}

	if (p_force || incoming.StencilWriteMask != current.StencilWriteMask)
		m_backend.SetStencilMask(incoming.StencilWriteMask);

	if (p_force || incoming.StencilOpFail != current.StencilOpFail || incoming.DepthOpFail != current.DepthOpFail || incoming.BothOpFail != current.BothOpFail)
		m_backend.SetStencilOperations(incoming.StencilOpFail, incoming.DepthOpFail, incoming.BothOpFail);

	if (p_force || incoming.BlendingEquation != current.BlendingEquation)
		m_backend.SetBlendingEquation(incoming.BlendingEquation);

	if (p_force ||
		incoming.BlendingSrcFactor != current.BlendingSrcFactor ||
		incoming.BlendingDestFactor != current.BlendingDestFactor)
	{
		m_backend.SetBlendingFunction(incoming.BlendingSrcFactor, incoming.BlendingDestFactor);
	}

	if (p_force || incoming.DepthFunc != current.DepthFunc)
		m_backend.SetDepthAlgorithm(incoming.DepthFunc);

	if (p_force || incoming.CullFace != current.CullFace)
		m_backend.SetCullFace(incoming.CullFace);

	if (p_force || incoming.FrontFace != current.FrontFace)
		m_backend.SetFrontFace(incoming.FrontFace);

	if (p_force || incoming.AlphaTest != current.AlphaTest)
		m_backend.SetCapability(Settings::ERenderingCapability::ALPHA_TEST, incoming.AlphaTest);

	if (p_force || incoming.AlphaFunc != current.AlphaFunc || incoming.AlphaRef != current.AlphaRef)
		m_backend.SetAlphaAlgorithm(incoming.AlphaFunc, incoming.AlphaRef);

	m_pipelineState = p_state;
}

