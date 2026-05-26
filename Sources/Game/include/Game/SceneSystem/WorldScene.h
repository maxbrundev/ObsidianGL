#pragma once

#include <OnyxEngine/SceneSystem/AScene.h>

#include "Game/Core/Blocks/EBlockType.h"
#include "Game/Core/Physics/RaycastHit.h"
#include "Game/Core/World/Settings/WorldSettings.h"
#include "Game/Core/World/World.h"
#include "Game/Core/Mesh/ChunkMeshBuilder.h"

namespace Game::Rendering
{
	class ChunkRenderer;
}

namespace Game::SceneSystem
{
	class WorldScene : public OnyxEngine::SceneSystem::AScene
	{
	public:
		WorldScene();
		~WorldScene() override = default;

		void Load() override;
		void Unload() override;
		void Update(float p_deltaTime) override;

		Game::Core::World::World& GetWorld() { return m_world; }

		void SetChunkRenderer(Rendering::ChunkRenderer* p_chunkRenderer) { m_chunkRenderer = p_chunkRenderer; }

		bool HasLookHit() const { return m_lookHitValid; }
		const Game::Core::Physics::RaycastHit& GetLookHit() const { return m_lookHit; }

	private:
		void UpdateLookHit();
		void HandleBlockInteraction();
		void UpdateChunkMeshes();

	private:
		static constexpr float ReachDistance = 8.0f;

		Game::Core::World::World m_world;
		Game::Core::Mesh::ChunkMeshBuilder m_meshBuilder;
		Rendering::ChunkRenderer* m_chunkRenderer = nullptr;
		Game::Core::Physics::RaycastHit m_lookHit;
		bool m_lookHitValid = false;
		Game::Core::Blocks::EBlockType m_activeBlock = Game::Core::Blocks::EBlockType::STONE;
	};
}
