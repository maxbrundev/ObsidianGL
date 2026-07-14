#pragma once

#include <array>
#include <memory>
#include <vector>

#include <OnyxCore/SceneSystem/AScene.h>
#include <OnyxRendering/Resources/Model.h>
#include <OnyxRendering/Resources/Material.h>

#include "Game/Core/Blocks/EBlockType.h"
#include "Game/Core/Physics/RaycastHit.h"
#include "Game/Core/World/Settings/WorldSettings.h"
#include "Game/Core/World/World.h"
#include "Game/Core/Mesh/ChunkMeshBuilder.h"

namespace Game::Rendering
{
	class ChunkRenderer;
}

namespace OnyxCore::ECS::Components
{
	class CMaterialRenderer;
}

namespace Game::SceneSystem
{
	class WorldScene : public OnyxCore::SceneSystem::AScene
	{
	public:
		WorldScene();
		~WorldScene() override = default;

		void Load() override;
		void Unload() override;
		void OnUpdate(float p_deltaTime) override;

		Game::Core::World::World& GetWorld() { return m_world; }

		void SetChunkRenderer(Rendering::ChunkRenderer* p_chunkRenderer) { m_chunkRenderer = p_chunkRenderer; }

		bool HasLookHit() const { return m_lookHitValid; }
		const Game::Core::Physics::RaycastHit& GetLookHit() const { return m_lookHit; }

	private:
		void UpdateLookHit();
		void HandleBlockInteraction();
		void UpdateChunkMeshes();
		void InitializeMaterials();
		void SetupSkybox();
		void SetupSponza();
		void SetupHelmet();

	private:
		static constexpr float ReachDistance = 8.0f;

		Game::Core::World::World m_world;
		Game::Core::Mesh::ChunkMeshBuilder m_meshBuilder;
		Rendering::ChunkRenderer* m_chunkRenderer = nullptr;
		Game::Core::Physics::RaycastHit m_lookHit;
		bool m_lookHitValid = false;
		Game::Core::Blocks::EBlockType m_activeBlock = Game::Core::Blocks::EBlockType::STONE;

		std::unique_ptr<OnyxRendering::Resources::Model> m_skyboxModel;
		OnyxRendering::Resources::Material* m_skyboxMaterial = nullptr;
		OnyxRendering::Resources::AShader* m_skyboxShader = nullptr;
		OnyxRendering::Resources::Texture* m_skyboxCubemap = nullptr;
		OnyxCore::ECS::Entity* m_skyboxEntity = nullptr;

		OnyxRendering::Resources::Model* m_sponzaModel = nullptr;
		OnyxRendering::Resources::Model* m_helmetModel = nullptr;
		OnyxRendering::Resources::Texture* m_flatNormalTexture = nullptr;

		OnyxRendering::Resources::Material m_unlitMaterial;
		OnyxRendering::Resources::Material m_lambertMaterial;
		OnyxRendering::Resources::Material m_standardMaterial;
	};
}
