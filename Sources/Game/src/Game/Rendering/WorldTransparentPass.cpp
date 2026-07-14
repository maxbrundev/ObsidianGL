#include "Game/Rendering/WorldTransparentPass.h"

#include <cmath>

#include <glm/glm.hpp>


#include <OnyxRendering/Core/Renderer.h>
#include <OnyxCore/Rendering/SceneRenderer.h>

#include "Game/Core/World/Settings/WorldSettings.h"
#include "Game/Rendering/ChunkRenderer.h"
#include "Game/SceneSystem/WorldScene.h"

Game::Rendering::WorldTransparentPass::WorldTransparentPass(OnyxRendering::Core::Renderer& p_renderer, WorldRenderContext& p_context) : OnyxRendering::Core::ARenderPass(p_renderer), m_context(p_context)
{
	m_waterState.DepthTest = true;
	m_waterState.DepthWriting = false;
	m_waterState.DepthFunc = OnyxRendering::Settings::EComparaisonAlgorithm::LESS;
	m_waterState.Culling = true;
	m_waterState.CullFace = OnyxRendering::Settings::ECullFace::BACK;
	m_waterState.FrontFace = OnyxRendering::Settings::EFrontFace::CCW;
	m_waterState.Blending = true;
	m_waterState.BlendingSrcFactor = OnyxRendering::Settings::EBlendingFactor::SRC_ALPHA;
	m_waterState.BlendingDestFactor = OnyxRendering::Settings::EBlendingFactor::ONE_MINUS_SRC_ALPHA;
}

void Game::Rendering::WorldTransparentPass::Draw(OnyxRendering::Data::PipelineState)
{
	auto* worldScene = static_cast<Game::SceneSystem::WorldScene*>(static_cast<OnyxCore::Rendering::SceneRenderer&>(m_renderer).GetSceneDescriptor().Scene);

	if (!worldScene || !m_context.ChunkRenderer)
	{
		return;
	}

	OnyxRendering::Driver& driver = m_renderer.GetDriver();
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

	m_context.ChunkRenderer->GetTerrainShader()->Bind();
	m_context.ChunkRenderer->GetTerrainShader()->SetUniform("uMVP", viewProj);

	const auto& frustum = m_context.GetActiveFrustum(worldScene->GetCamera()->GetFrustum());

	m_context.ChunkRenderer->DrawWater(m_waterState, world.GetChunks(), playerCX, playerCZ, renderDistance, frustum, driver);
}
