#pragma once

#include <memory>

#include <SDL3/SDL.h>

#include <OnyxEngine/Core/Context.h>
#include <OnyxEngine/Rendering/Passes/DebugPass.h>
#include <OnyxEngine/Rendering/SceneRenderer.h>
#include <OnyxEngine/Tools/Time/FPSCounter.h>

#include "Game/Rendering/WorldOpaquePass.h"
#include "Game/Rendering/WorldRenderContext.h"
#include "Game/SceneSystem/WorldScene.h"

namespace Game::Core
{
	class Game
	{
	public:
		Game(OnyxEngine::Core::Context& p_context);
		~Game();

		Game(const Game&) = delete;
		Game& operator=(const Game&) = delete;

		void OnEvent(SDL_Event& p_event);

		void PreUpdate();
		void Update(float p_deltaTime);
		void PostUpdate();

	private:
		void RenderScene(OnyxEngine::SceneSystem::AScene& p_scene);
		void UpdateWindowTitle();

	private:
		OnyxEngine::Core::Context& m_context;
		OnyxEngine::Rendering::SceneRenderer m_sceneRenderer;

		std::unique_ptr<SceneSystem::WorldScene> m_worldScene;
		Rendering::WorldRenderContext m_worldContext;

		Rendering::WorldOpaquePass* m_worldOpaquePass = nullptr;
		OnyxEngine::Rendering::Passes::DebugPass* m_debugPass = nullptr;

		OnyxEngine::Tools::Time::FPSCounter m_fpsCounter;
	};
}
