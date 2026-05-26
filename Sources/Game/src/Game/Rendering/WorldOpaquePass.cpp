#include "Game/Rendering/WorldOpaquePass.h"

#include <cmath>

#include <glm/glm.hpp>

#include <ObsidianGL/FixedFunctionState.h>

#include <OnyxEngine/Rendering/Renderer.h>

#include "Game/Core/Chunks/ChunkKey.h"
#include "Game/Core/Physics/RaycastHit.h"
#include "Game/Core/World/Settings/WorldSettings.h"
#include "Game/SceneSystem/WorldScene.h"

Game::Rendering::WorldOpaquePass::WorldOpaquePass(OnyxEngine::Rendering::Renderer& p_renderer, WorldRenderContext& p_context)
	: ARenderPass(p_renderer)
	, m_context(p_context)
{
}

void Game::Rendering::WorldOpaquePass::Initialize()
{
	m_opaqueState.DepthTest = true;
	m_opaqueState.DepthWriting = true;
	m_opaqueState.DepthFunc = OnyxEngine::Rendering::Settings::EComparaisonAlgorithm::LESS;
	m_opaqueState.Culling = true;
	m_opaqueState.CullFace = OnyxEngine::Rendering::Settings::ECullFace::BACK;
	m_opaqueState.FrontFace = OnyxEngine::Rendering::Settings::EFrontFace::CCW;
	m_opaqueState.Blending = false;
	m_opaqueState.AlphaTest = true;
	m_opaqueState.AlphaFunc = OnyxEngine::Rendering::Settings::EComparaisonAlgorithm::GREATER_EQUAL;
	m_opaqueState.AlphaRef = 0.5f;

	m_chunkRenderer.Initialize(m_renderer.GetDriver());
}

void Game::Rendering::WorldOpaquePass::Shutdown()
{
	m_chunkRenderer.Shutdown();
}

void Game::Rendering::WorldOpaquePass::Draw(OnyxEngine::Rendering::Data::PipelineState, OnyxEngine::SceneSystem::AScene* p_scene)
{
	auto* worldScene = static_cast<Game::SceneSystem::WorldScene*>(p_scene);

	if (!worldScene)
	{
		return;
	}

	OnyxEngine::Rendering::Driver& driver = m_renderer.GetDriver();
	Core::World::World& world = worldScene->GetWorld();

	const glm::vec3 cameraPosition = worldScene->GetCameraPosition();
	const int playerCX = static_cast<int>(std::floor(cameraPosition.x / Game::Core::World::Settings::CHUNK_SIZE));
	const int playerCZ = static_cast<int>(std::floor(cameraPosition.z / Game::Core::World::Settings::CHUNK_SIZE));

	int renderDistance = Game::Core::World::Settings::RENDER_DISTANCE;

	if (world.IsFrozen())
	{
		for (const auto& [key, chunk] : world.GetChunks())
		{
			renderDistance = std::max(renderDistance, std::abs(key.first - playerCX));
			renderDistance = std::max(renderDistance, std::abs(key.second - playerCZ));
		}
	}

	const glm::mat4 view = worldScene->GetCamera()->GetViewMatrix();
	const glm::mat4 proj = worldScene->GetCamera()->GetProjectionMatrix();
	const glm::mat4 viewProj = proj * view;

	if (m_context.UseProgram)
	{
		m_chunkRenderer.GetTerrainShader()->Bind();
		m_chunkRenderer.GetTerrainShader()->SetUniform("uMVP", viewProj);
	}
	else
	{
		driver.SetShader(0);
		ObsidianGL::FixedFunctionState fixedFunction;
		fixedFunction.ModelViewMatrix = glm::mat4(1.0f);
		fixedFunction.ProjectionMatrix = viewProj;
		driver.SetFixedFunction(fixedFunction);
	}

	const auto& frustum = m_context.GetActiveFrustum(worldScene->GetCamera()->GetFrustum());

	m_chunkRenderer.DrawOpaque(m_opaqueState, world.GetChunks(), playerCX, playerCZ, renderDistance, frustum, driver);

	if (m_debugPass && m_debugPass->IsEnabled())
	{
		for (int dx = -renderDistance; dx <= renderDistance; ++dx)
		{
			for (int dz = -renderDistance; dz <= renderDistance; ++dz)
			{
				const Game::Core::Chunks::ChunkKey key = { playerCX + dx, playerCZ + dz };

				if (world.GetChunks().find(key) == world.GetChunks().end())
				{
					continue;
				}

				const glm::vec3 aabbMin(static_cast<float>(key.first * Game::Core::World::Settings::CHUNK_SIZE), 0.0f, static_cast<float>(key.second * Game::Core::World::Settings::CHUNK_SIZE));
				const glm::vec3 aabbMax(static_cast<float>((key.first + 1) * Game::Core::World::Settings::CHUNK_SIZE), static_cast<float>(Game::Core::World::Settings::CHUNK_HEIGHT), static_cast<float>((key.second + 1) * Game::Core::World::Settings::CHUNK_SIZE));

				if (!frustum.AABBInFrustum(aabbMin, aabbMax))
				{
					continue;
				}

				m_debugPass->PushAABB(aabbMin, aabbMax, { 0.0f, 1.0f, 0.0f, 1.0f });
			}
		}

		if (worldScene->HasLookHit())
		{
			const Game::Core::Physics::RaycastHit& hit = worldScene->GetLookHit();
			constexpr float inflate = 0.002f;

			const glm::vec3 outlineMin(
				static_cast<float>(hit.BlockPosition.x) - inflate,
				static_cast<float>(hit.BlockPosition.y) - inflate,
				static_cast<float>(hit.BlockPosition.z) - inflate
			);
			const glm::vec3 outlineMax(
				static_cast<float>(hit.BlockPosition.x + 1) + inflate,
				static_cast<float>(hit.BlockPosition.y + 1) + inflate,
				static_cast<float>(hit.BlockPosition.z + 1) + inflate
			);

			m_debugPass->PushAABB(outlineMin, outlineMax, { 0.0f, 0.0f, 0.0f, 1.0f });
		}
	}
}
