#include "Game/SceneSystem/WorldScene.h"

#include <cmath>
#include <functional>

#include <OnyxEngine/Inputs/InputManager.h>
#include <OnyxEngine/Tools/Globals/ServiceLocator.h>

#include "Game/Core/Chunks/Chunk.h"
#include "Game/Core/Chunks/ChunkKey.h"
#include "Game/Core/Mesh/ChunkMeshData.h"
#include "Game/Rendering/ChunkRenderer.h"

Game::SceneSystem::WorldScene::WorldScene() : AScene("WorldScene")
{
}

void Game::SceneSystem::WorldScene::Load()
{
	m_camera.SetFov(70.0f);
	m_camera.SetNear(0.1f);
	m_camera.SetFar(500.0f);
	m_camera.SetClearColor(glm::vec3(0.53f, 0.81f, 0.98f));

	m_cameraPosition = glm::vec3(8.0f, 42.0f, 8.0f);
	m_cameraRotation = glm::quat(glm::vec3(0.0f));

	m_cameraController.SetSpeed(70.0f);

	m_world.Initialize();
}

void Game::SceneSystem::WorldScene::Unload()
{
	m_world.Shutdown();
}

void Game::SceneSystem::WorldScene::Update(float p_deltaTime)
{
	m_cameraController.Update(p_deltaTime);
	m_world.Update(m_cameraPosition.x, m_cameraPosition.z, Game::Core::World::Settings::RENDER_DISTANCE);

	UpdateChunkMeshes();
	UpdateLookHit();
	HandleBlockInteraction();
}

void Game::SceneSystem::WorldScene::UpdateLookHit()
{
	const glm::vec3 forward = m_cameraRotation * glm::vec3(0.0f, 0.0f, 1.0f);
	m_lookHitValid = m_world.Raycast(m_cameraPosition, forward, ReachDistance, m_lookHit);
}

void Game::SceneSystem::WorldScene::HandleBlockInteraction()
{
	if (!m_lookHitValid)
	{
		return;
	}

	auto& inputManager = OnyxEngine::Tools::Globals::ServiceLocator::Get<OnyxEngine::Inputs::InputManager>();

	if (inputManager.GetMouseButtonState(OnyxEngine::Inputs::EMouseButton::MOUSE_BUTTON_LEFT) == OnyxEngine::Inputs::EMouseButtonState::MOUSE_DOWN)
	{
		m_world.SetBlock(m_lookHit.BlockPosition.x, m_lookHit.BlockPosition.y, m_lookHit.BlockPosition.z, Core::Blocks::EBlockType::AIR);

		return;
	}

	if (inputManager.GetMouseButtonState(OnyxEngine::Inputs::EMouseButton::MOUSE_BUTTON_RIGHT) == OnyxEngine::Inputs::EMouseButtonState::MOUSE_DOWN)
	{
		const glm::ivec3 placePosition = m_lookHit.BlockPosition + m_lookHit.FaceNormal;
		m_world.SetBlock(placePosition.x, placePosition.y, placePosition.z, m_activeBlock);
	}
}

void Game::SceneSystem::WorldScene::UpdateChunkMeshes()
{
	if (!m_chunkRenderer)
	{
		return;
	}

	const int playerCX = static_cast<int>(std::floor(m_cameraPosition.x / Game::Core::World::Settings::CHUNK_SIZE));
	const int playerCZ = static_cast<int>(std::floor(m_cameraPosition.z / Game::Core::World::Settings::CHUNK_SIZE));

	const int generationDistance = Game::Core::World::Settings::RENDER_DISTANCE + 1;
	int meshBudget = 8;

	auto& chunks = m_world.GetChunks();

	auto tryUpload = [&](int p_dx, int p_dz)
	{
		if (meshBudget <= 0)
		{
			return;
		}

		const Game::Core::Chunks::ChunkKey key = { playerCX + p_dx, playerCZ + p_dz };
		auto it = chunks.find(key);

		if (it == chunks.end() || !it->second->MeshDirty)
		{
			return;
		}

		Core::Chunks::Chunk& chunk = *it->second;

		if (!chunk.NeighborChunks.Left || !chunk.NeighborChunks.Right || !chunk.NeighborChunks.Top || !chunk.NeighborChunks.Bottom)
		{
			return;
		}

		const Core::Mesh::ChunkMeshData meshData = m_meshBuilder.Build(chunk);

		m_chunkRenderer->UploadChunkMesh(chunk, meshData);
		chunk.MeshDirty = false;
		chunk.MeshReady = true;
		--meshBudget;
	};

	auto walkRing = [&](int p_radius, std::function<void(int, int)> p_func)
	{
		if (p_radius == 0)
		{
			p_func(0, 0);

			return;
		}

		for (int dx = -p_radius; dx <= p_radius; ++dx)
		{
			p_func(dx, -p_radius);
		}

		for (int dz = -p_radius + 1; dz <= p_radius; ++dz)
		{
			p_func(p_radius, dz);
		}

		for (int dx = p_radius - 1; dx >= -p_radius; --dx)
		{
			p_func(dx, p_radius);
		}

		for (int dz = p_radius - 1; dz >= -p_radius + 1; --dz)
		{
			p_func(-p_radius, dz);
		}
	};

	for (int radius = 0; radius <= generationDistance && meshBudget > 0; ++radius)
	{
		walkRing(radius, tryUpload);
	}
}
