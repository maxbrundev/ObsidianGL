#include "OnyxRendering/Core/ARenderer.h"

#include "OnyxRendering/Settings/ETextureFilteringMode.h"
#include "OnyxRendering/Settings/EUniformType.h"
#include "OnyxRendering/Resources/Loaders/TextureLoader.h"

static constexpr uint8_t SLOT_MODEL = 0;

OnyxRendering::Core::ARenderer::ARenderer(OnyxRendering::Driver& p_driver) :
m_driver(p_driver)
{
	m_emptyTexture = OnyxRendering::Resources::Loaders::TextureLoader::CreatePixel(255, 255, 255, 255);
}

OnyxRendering::Core::ARenderer::~ARenderer()
{
	OnyxRendering::Resources::Loaders::TextureLoader::Destroy(m_emptyTexture);
}

void OnyxRendering::Core::ARenderer::SetViewport(int32_t p_x, int32_t p_y, uint32_t p_width, uint32_t p_height) const
{
	m_driver.SetViewport(p_x, p_y, p_width, p_height);
}

void OnyxRendering::Core::ARenderer::Clear(bool p_colorBuffer, bool p_depthBuffer, bool p_stencilBuffer, const glm::vec4& p_color)
{
	m_driver.Clear(p_colorBuffer, p_depthBuffer, p_stencilBuffer, p_color);
}

void OnyxRendering::Core::ARenderer::BeginFrame(const OnyxRendering::Data::FrameDescriptor& p_frameDescriptor)
{
	m_frameDescriptor = p_frameDescriptor;

	SetViewport(0, 0, p_frameDescriptor.Width, p_frameDescriptor.Height);

	if (p_frameDescriptor.Camera)
	{
		p_frameDescriptor.Camera->ComputeMatrices(
			p_frameDescriptor.Width,
			p_frameDescriptor.Height);

		Clear(p_frameDescriptor.Camera->GetClearColorBuffer(), p_frameDescriptor.Camera->GetClearDepthBuffer(), false, glm::vec4(p_frameDescriptor.Camera->GetClearColor(), 1.0f));
	}
}

void OnyxRendering::Core::ARenderer::EndFrame()
{
	m_driver.OnFrameCompleted();
}

void OnyxRendering::Core::ARenderer::Draw(OnyxRendering::Data::PipelineState p_pipelineState, const OnyxRendering::Entities::Drawable& p_drawable)
{
	auto* material = p_drawable.Material;
	auto* mesh = p_drawable.Mesh;

	if (!mesh || !material) return;

	m_driver.SetUniform(SLOT_MODEL, p_drawable.EngineDescriptor.ModelMatrix);

	auto stateMask = material->GenerateStateMask();
	p_pipelineState.DepthWriting = stateMask.DepthWriting;
	p_pipelineState.Blending = stateMask.Blendable;
	p_pipelineState.DepthTest = stateMask.DepthTest;
	p_pipelineState.ColorWritingMask = { stateMask.ColorWriting, stateMask.ColorWriting, stateMask.ColorWriting, stateMask.ColorWriting };
	p_pipelineState.Culling = stateMask.BackFaceCulling || stateMask.FrontFaceCulling;

	if (p_pipelineState.Culling)
	{
		if (stateMask.BackFaceCulling && stateMask.FrontFaceCulling)
		{
			p_pipelineState.CullFace = OnyxRendering::Settings::ECullFace::FRONT_AND_BACK;
		}
		else
		{
			p_pipelineState.CullFace = stateMask.BackFaceCulling ? OnyxRendering::Settings::ECullFace::BACK : OnyxRendering::Settings::ECullFace::FRONT;
		}
	}

	material->Bind(m_emptyTexture);

	m_driver.Draw(p_pipelineState, *mesh, p_drawable.PrimitiveMode, static_cast<uint32_t>(material->GetGPUInstances()));
}
