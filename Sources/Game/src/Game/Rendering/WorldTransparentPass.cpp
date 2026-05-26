#include "Game/Rendering/WorldTransparentPass.h"

#include <cmath>

#include <glm/glm.hpp>

#include <ObsidianGL/FixedFunctionState.h>

#include <OnyxEngine/Rendering/Renderer.h>

#include "Game/Core/World/Settings/WorldSettings.h"
#include "Game/Rendering/ChunkRenderer.h"
#include "Game/SceneSystem/WorldScene.h"

Game::Rendering::WorldTransparentPass::WorldTransparentPass(OnyxEngine::Rendering::Renderer& p_renderer, WorldRenderContext& p_context) : ARenderPass(p_renderer), m_context(p_context)
{
	m_waterState.DepthTest = true;
	m_waterState.DepthWriting = false;
	m_waterState.DepthFunc = OnyxEngine::Rendering::Settings::EComparaisonAlgorithm::LESS;
	m_waterState.Culling = true;
	m_waterState.CullFace = OnyxEngine::Rendering::Settings::ECullFace::BACK;
	m_waterState.FrontFace = OnyxEngine::Rendering::Settings::EFrontFace::CCW;
	m_waterState.Blending = true;
	m_waterState.BlendingSrcFactor = OnyxEngine::Rendering::Settings::EBlendingFactor::SRC_ALPHA;
	m_waterState.BlendingDestFactor = OnyxEngine::Rendering::Settings::EBlendingFactor::ONE_MINUS_SRC_ALPHA;
}

void Game::Rendering::WorldTransparentPass::Draw(OnyxEngine::Rendering::Data::PipelineState, OnyxEngine::SceneSystem::AScene* p_scene)
{
	auto* worldScene = static_cast<Game::SceneSystem::WorldScene*>(p_scene);

	if (!worldScene || !m_context.ChunkRenderer)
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
		m_context.ChunkRenderer->GetTerrainShader()->Bind();
		m_context.ChunkRenderer->GetTerrainShader()->SetUniform("uMVP", viewProj);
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

	m_context.ChunkRenderer->DrawWater(m_waterState, world.GetChunks(), playerCX, playerCZ, renderDistance, frustum, driver);
}
