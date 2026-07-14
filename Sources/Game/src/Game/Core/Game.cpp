#include "Game/Core/Game.h"

#include <string>

#include <glm/vec3.hpp>

#include <OnyxDebug/Logger.h>
#include <OnyxRendering/Data/FrameDescriptor.h>
#include <OnyxRendering/Features/FrameInfoRenderFeature.h>
#include <OnyxRendering/Features/EngineBufferRenderFeature.h>
#include <OnyxRendering/Features/LightingRenderFeature.h>
#include <OnyxRendering/Settings/PassOrder.h>
#include <OnyxCore/Rendering/Passes/OpaquePass.h>

#include "Game/Rendering/WorldTransparentPass.h"

Game::Core::Game::Game(OnyxCore::Context& p_context) :
m_context(p_context),
m_sceneRenderer(*p_context.Driver, *p_context.Display)
{
	SDL_SetAppMetadata("MinecraftClone", "0.1", "com.obsidianGL.minecraft");

	m_sceneRenderer.AddPass<OnyxCore::Rendering::Passes::OpaquePass>("SceneOpaque", OnyxRendering::Settings::PassOrder::Background);

	auto& opaquePass = m_sceneRenderer.AddPass<Rendering::WorldOpaquePass>("WorldOpaque", OnyxRendering::Settings::PassOrder::Opaque, m_worldContext);
	m_sceneRenderer.AddPass<Rendering::WorldTransparentPass>("WorldTransparent", OnyxRendering::Settings::PassOrder::Transparent, m_worldContext);
	auto& debugPass = m_sceneRenderer.AddPass<OnyxCore::Rendering::Passes::DebugPass>("Debug", OnyxRendering::Settings::PassOrder::Debug);

	m_sceneRenderer.AddFeature<OnyxRendering::Features::EngineBufferRenderFeature>();
	m_sceneRenderer.AddFeature<OnyxRendering::Features::LightingRenderFeature>();
	m_sceneRenderer.AddFeature<OnyxRendering::Features::FrameInfoRenderFeature>();

	m_worldOpaquePass = &opaquePass;
	m_debugPass = &debugPass;

	opaquePass.SetDebugPass(m_debugPass);
	opaquePass.Initialize();
	debugPass.Initialize();

	m_worldScene = std::make_unique<SceneSystem::WorldScene>();
	m_context.SceneManager.LoadScene(m_worldScene.get());

	m_worldContext.ChunkRenderer = &opaquePass.GetChunkRenderer();
	m_worldScene->SetChunkRenderer(&opaquePass.GetChunkRenderer());
}

Game::Core::Game::~Game()
{
	if (m_worldOpaquePass)
	{
		m_worldOpaquePass->Shutdown();
	}

	m_context.SceneManager.UnloadCurrentScene();
	m_worldScene.reset();
}

void Game::Core::Game::OnEvent(SDL_Event& p_event)
{
	if (p_event.type == SDL_EVENT_KEY_DOWN && p_event.key.scancode == SDL_SCANCODE_P)
	{
		m_worldContext.ToggleProgram();

		ONYX_LOG_INFO(std::string("Rendering: ") + (m_worldContext.UseProgram ? "PROGRAM" : "FIXED-FUNCTION"));
	}

	if (p_event.type == SDL_EVENT_KEY_DOWN && p_event.key.scancode == SDL_SCANCODE_F)
	{
		m_worldContext.ToggleFrustumFreeze(m_worldScene->GetCamera()->GetFrustum());

		ONYX_LOG_INFO("Frustum: TOGGLED");
	}

	if (p_event.type == SDL_EVENT_KEY_DOWN && p_event.key.scancode == SDL_SCANCODE_G)
	{
		if (m_debugPass)
		{
			m_debugPass->SetEnabled(!m_debugPass->IsEnabled());
		}

		ONYX_LOG_INFO(std::string("Debug draw: ") + ((m_debugPass && m_debugPass->IsEnabled()) ? "ON" : "OFF"));
	}

	if (p_event.type == SDL_EVENT_KEY_DOWN && p_event.key.scancode == SDL_SCANCODE_T)
	{
		m_worldScene->GetWorld().ToggleFreeze();

		ONYX_LOG_INFO(std::string("World generation: ") + (m_worldScene->GetWorld().IsFrozen() ? "FROZEN" : "ACTIVE"));
	}

	m_context.Device->DispatchEvent(p_event);
}

void Game::Core::Game::PreUpdate()
{

	m_context.Device->PollEvents();
}

void Game::Core::Game::Update(float p_deltaTime)
{

	OnyxCore::SceneSystem::AScene* scene = m_context.SceneManager.GetCurrentScene();

	if (!scene)
	{
		return;
	}

	m_sceneRenderer.DisplayClear();

	scene->Update(p_deltaTime);

	m_fpsCounter.Update(p_deltaTime);
	UpdateWindowTitle();

	RenderScene(*scene);
}

void Game::Core::Game::PostUpdate()
{

	m_sceneRenderer.DisplayCompose();
	m_sceneRenderer.DisplayPresent();
	m_context.InputManager->Clear();
}

void Game::Core::Game::RenderScene(OnyxCore::SceneSystem::AScene& p_scene)
{

	const auto [windowWidth, windowHeight] = m_context.Window->GetSize();

	OnyxRendering::Data::FrameDescriptor frameInfo;
	frameInfo.Width = static_cast<uint16_t>(windowWidth);
	frameInfo.Height = static_cast<uint16_t>(windowHeight);
	frameInfo.Camera = p_scene.GetCamera();
	frameInfo.CameraPosition = p_scene.GetCameraPosition();

	m_sceneRenderer.BeginFrame(frameInfo);
	m_sceneRenderer.DrawScene(&p_scene);
	m_sceneRenderer.EndFrame();
}

void Game::Core::Game::UpdateWindowTitle()
{
	const glm::vec3 position = m_worldScene->GetCameraPosition();

	std::string title = "MinecraftClone (";
	title += m_worldContext.UseProgram ? "Program" : "Fixed-Function";
	title += ") | FPS: " + std::to_string(static_cast<int>(m_fpsCounter.GetFPS()));
	title += " | Pos: (" + std::to_string(static_cast<int>(position.x)) + ", " + std::to_string(static_cast<int>(position.y)) + ", " + std::to_string(static_cast<int>(position.z)) + ")";

	m_context.Window->SetTitle(title);
}
