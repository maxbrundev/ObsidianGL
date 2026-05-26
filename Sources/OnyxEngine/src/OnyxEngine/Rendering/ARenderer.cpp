#include "OnyxEngine/Rendering/ARenderer.h"

#include "OnyxEngine/Rendering/Settings/ETextureFilteringMode.h"
#include "OnyxEngine/Rendering/Settings/EUniformType.h"
#include "OnyxEngine/Resources/Loaders/TextureLoader.h"

static constexpr uint8_t SLOT_MODEL = 0;
static constexpr uint8_t SLOT_VIEW = 1;
static constexpr uint8_t SLOT_PROJECTION = 2;
static constexpr uint8_t SLOT_CAM_POS = 3;
static constexpr uint8_t SLOT_TIME = 4;

OnyxEngine::Rendering::ARenderer::ARenderer(Driver& p_driver) :
m_driver(p_driver)
{
	m_emptyTexture = Resources::Loaders::TextureLoader::CreatePixel(255, 255, 255, 255);
}

OnyxEngine::Rendering::ARenderer::~ARenderer()
{
	Resources::Loaders::TextureLoader::Destroy(m_emptyTexture);
}

void OnyxEngine::Rendering::ARenderer::SetViewport(int32_t p_x, int32_t p_y, uint32_t p_width, uint32_t p_height) const
{
	m_driver.SetViewport(p_x, p_y, p_width, p_height);
}

void OnyxEngine::Rendering::ARenderer::Clear(bool p_colorBuffer, bool p_depthBuffer, bool p_stencilBuffer, const glm::vec4& p_color)
{
	m_driver.Clear(p_colorBuffer, p_depthBuffer, p_stencilBuffer, p_color);
}

void OnyxEngine::Rendering::ARenderer::BeginFrame(const FrameInfo& p_frameDescriptor)
{
	m_frameDescriptor = p_frameDescriptor;

	SetViewport(0, 0, p_frameDescriptor.Width, p_frameDescriptor.Height);

	if (p_frameDescriptor.Camera)
	{
		p_frameDescriptor.Camera->ComputeMatrices(
			p_frameDescriptor.Width,
			p_frameDescriptor.Height,
			p_frameDescriptor.CameraPosition,
			p_frameDescriptor.CameraRotation);

		Clear(p_frameDescriptor.Camera->GetClearColorBuffer(), p_frameDescriptor.Camera->GetClearDepthBuffer(), false, glm::vec4(p_frameDescriptor.Camera->GetClearColor(), 1.0f));
		UpdateViewProjectionMatrices(const_cast<Entities::Camera*>(p_frameDescriptor.Camera)->GetViewMatrix(), const_cast<Entities::Camera*>(p_frameDescriptor.Camera)->GetProjectionMatrix(), p_frameDescriptor.CameraPosition);
	}
}

void OnyxEngine::Rendering::ARenderer::EndFrame()
{
	m_driver.OnFrameCompleted();
}

void OnyxEngine::Rendering::ARenderer::Draw(Data::PipelineState p_pso, const Entities::Drawable& p_drawable)
{
	auto* material = p_drawable.Material;
	auto* mesh = p_drawable.Mesh;

	if (!mesh || !material) return;

	m_driver.SetUniform(SLOT_MODEL, p_drawable.EngineDescriptor.ModelMatrix);

	auto stateMask = material->GenerateStateMask();
	p_pso.DepthWriting = stateMask.DepthWriting;
	p_pso.Blending = stateMask.Blendable;
	p_pso.DepthTest = stateMask.DepthTest;
	p_pso.ColorWritingMask = { stateMask.ColorWriting, stateMask.ColorWriting, stateMask.ColorWriting, stateMask.ColorWriting };
	p_pso.Culling = stateMask.BackFaceCulling || stateMask.FrontFaceCulling;

	if (p_pso.Culling)
	{
		if (stateMask.BackFaceCulling && stateMask.FrontFaceCulling)
		{
			p_pso.CullFace = Settings::ECullFace::FRONT_AND_BACK;
		}
		else
		{
			p_pso.CullFace = stateMask.BackFaceCulling ? Settings::ECullFace::BACK : Settings::ECullFace::FRONT;
		}
	}

	material->Bind(m_emptyTexture);

	m_driver.Draw(p_pso, *mesh, p_drawable.PrimitiveMode, 1);
}

void OnyxEngine::Rendering::ARenderer::UpdateViewProjectionMatrices(const glm::mat4& p_view, const glm::mat4& p_projection, const glm::vec3& p_cameraPosition)
{
	m_driver.SetUniform(SLOT_VIEW, p_view);
	m_driver.SetUniform(SLOT_PROJECTION, p_projection);
	m_driver.SetUniform(SLOT_CAM_POS, p_cameraPosition);
}

void OnyxEngine::Rendering::ARenderer::UpdateTime(float p_time)
{
	m_driver.SetUniform(SLOT_TIME, p_time);
}
