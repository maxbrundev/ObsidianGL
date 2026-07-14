#pragma once

#include <memory>

#include <SDL3/SDL.h>

#include <OnyxCore/Context.h>
#include <OnyxCore/Rendering/Passes/DebugPass.h>
#include <OnyxCore/Rendering/SceneRenderer.h>
#include <OnyxTools/Time/FPSCounter.h>

#include "Game/Rendering/WorldOpaquePass.h"
#include "Game/Rendering/WorldRenderContext.h"
#include "Game/SceneSystem/WorldScene.h"

namespace Game::Core
{
	class Game
	{
	public:
		Game(OnyxCore::Context& p_context);
		~Game();

		Game(const Game&) = delete;
		Game& operator=(const Game&) = delete;

		void OnEvent(SDL_Event& p_event);

		void PreUpdate();
		void Update(float p_deltaTime);
		void PostUpdate();

	private:
		void RenderScene(OnyxCore::SceneSystem::AScene& p_scene);
		void UpdateWindowTitle();

	private:
		OnyxCore::Context& m_context;
		OnyxCore::Rendering::SceneRenderer m_sceneRenderer;

		std::unique_ptr<SceneSystem::WorldScene> m_worldScene;
		Rendering::WorldRenderContext m_worldContext;

		Rendering::WorldOpaquePass* m_worldOpaquePass = nullptr;
		OnyxCore::Rendering::Passes::DebugPass* m_debugPass = nullptr;

		OnyxTools::Time::FPSCounter m_fpsCounter;
	};
}
