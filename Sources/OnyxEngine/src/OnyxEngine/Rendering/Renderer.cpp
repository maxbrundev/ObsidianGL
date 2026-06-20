#include "OnyxEngine/Rendering/Renderer.h"

#include "OnyxEngine/Rendering/Passes/ARenderPass.h"
#include "OnyxEngine/Rendering/Features/ARenderFeature.h"

OnyxEngine::Rendering::Renderer::Renderer(Driver& p_driver, Context::IDisplay& p_display) :
ARenderer(p_driver),
m_display(p_display)
{
}

void OnyxEngine::Rendering::Renderer::BeginFrame(const FrameInfo& p_frameDescriptor)
{
	ARenderer::BeginFrame(p_frameDescriptor);

	for (const auto& [typeID, feature] : m_features)
	{
		if (feature->IsEnabled())
			feature->OnBeginFrame(p_frameDescriptor);
	}

	for (const auto& [order, pass] : m_passes)
	{
		if (pass.second->IsEnabled())
			pass.second->OnBeginFrame(p_frameDescriptor);
	}
}

void OnyxEngine::Rendering::Renderer::DrawFrame(SceneSystem::AScene* p_scene)
{
	Data::PipelineState defaultState = m_driver.CreatePipelineState();

	for (const auto& [order, pass] : m_passes)
	{
		SetViewport(0, 0, m_frameDescriptor.Width, m_frameDescriptor.Height);

		if (pass.second->IsEnabled())
			pass.second->Draw(defaultState, p_scene);
	}
}

void OnyxEngine::Rendering::Renderer::EndFrame()
{
	for (const auto& [order, pass] : m_passes)
	{
		if (pass.second->IsEnabled())
			pass.second->OnEndFrame();
	}

	for (const auto& [typeID, feature] : m_features)
	{
		if (feature->IsEnabled())
			feature->OnEndFrame();
	}

	ARenderer::EndFrame();
}

void OnyxEngine::Rendering::Renderer::Draw(Data::PipelineState p_pso, const Entities::Drawable& p_drawable)
{
	for (const auto& [typeID, feature] : m_features)
	{
		if (feature->IsEnabled())
			feature->OnBeforeDraw(p_pso, p_drawable);
	}

	ARenderer::Draw(p_pso, p_drawable);

	for (const auto& [typeID, feature] : m_features)
	{
		if (feature->IsEnabled())
			feature->OnAfterDraw(p_drawable);
	}
}

void OnyxEngine::Rendering::Renderer::DisplayCompose() const
{
	m_display.Compose();
}

void OnyxEngine::Rendering::Renderer::DisplayPresent() const
{
	m_display.Present();
}

void OnyxEngine::Rendering::Renderer::DisplayClear() const
{
	m_display.Clear();
}
