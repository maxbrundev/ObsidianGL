#include "Game/SceneSystem/WorldScene.h"

#include <cmath>
#include <functional>

#include <OnyxWindowing/Inputs/InputManager.h>
#include <OnyxCore/Global/ServiceLocator.h>
#include <OnyxCore/ECS/Entity.h>
#include <OnyxCore/ECS/Components/CModelRenderer.h>
#include <OnyxCore/ECS/Components/CMaterialRenderer.h>

#include <OnyxCore/Managers/MaterialManager.h>
#include <OnyxCore/Managers/ModelManager.h>
#include <OnyxCore/Managers/ShaderManager.h>
#include <OnyxCore/Managers/TextureManager.h>

#include <OnyxRendering/Driver.h>
#include <OnyxRendering/Geometry/Vertex.h>
#include <OnyxRendering/RHI/EBackendType.h>
#include <OnyxRendering/Resources/Model.h>
#include <OnyxRendering/Resources/Parsers/MaterialData.h>
#include <OnyxRendering/Resources/Loaders/TextureLoader.h>
#include <OnyxRendering/Resources/Shader.inl>
#include <OnyxRendering/Settings/ETextureFilteringMode.h>
#include <OnyxRendering/Settings/EWrapMode.h>

#include "Game/Core/Chunks/Chunk.h"
#include "Game/Core/Chunks/ChunkKey.h"
#include "Game/Core/Mesh/ChunkMeshData.h"
#include "Game/Rendering/ChunkRenderer.h"
#include "Game/Resources/Shaders/SkyboxShader.h"
#include "Game/Resources/Shaders/StandardShader.h"
#include "Game/Resources/Shaders/UnlitShader.h"
#include "Game/Resources/Shaders/LambertShader.h"

namespace
{
	std::vector<OnyxRendering::Geometry::Vertex> BuildSkyboxCube()
	{
		const glm::vec3 positions[36] =
		{
			{ 1.0f, -1.0f, -1.0f }, { 1.0f, 1.0f, -1.0f }, { 1.0f, 1.0f, 1.0f },
			{ 1.0f, -1.0f, -1.0f }, { 1.0f, 1.0f, 1.0f }, { 1.0f, -1.0f, 1.0f },
			{ -1.0f, -1.0f, 1.0f }, { -1.0f, 1.0f, 1.0f }, { -1.0f, 1.0f, -1.0f },
			{ -1.0f, -1.0f, 1.0f }, { -1.0f, 1.0f, -1.0f }, { -1.0f, -1.0f, -1.0f },
			{ -1.0f, 1.0f, -1.0f }, { -1.0f, 1.0f, 1.0f }, { 1.0f, 1.0f, 1.0f },
			{ -1.0f, 1.0f, -1.0f }, { 1.0f, 1.0f, 1.0f }, { 1.0f, 1.0f, -1.0f },
			{ -1.0f, -1.0f, 1.0f }, { -1.0f, -1.0f, -1.0f }, { 1.0f, -1.0f, -1.0f },
			{ -1.0f, -1.0f, 1.0f }, { 1.0f, -1.0f, -1.0f }, { 1.0f, -1.0f, 1.0f },
			{ 1.0f, -1.0f, 1.0f }, { 1.0f, 1.0f, 1.0f }, { -1.0f, 1.0f, 1.0f },
			{ 1.0f, -1.0f, 1.0f }, { -1.0f, 1.0f, 1.0f }, { -1.0f, -1.0f, 1.0f },
			{ -1.0f, -1.0f, -1.0f }, { -1.0f, 1.0f, -1.0f }, { 1.0f, 1.0f, -1.0f },
			{ -1.0f, -1.0f, -1.0f }, { 1.0f, 1.0f, -1.0f }, { 1.0f, -1.0f, -1.0f }
		};

		const glm::vec4 white(1.0f);
		const glm::vec3 noNormal(0.0f);
		const glm::vec2 noUV(0.0f);

		std::vector<OnyxRendering::Geometry::Vertex> vertices;
		vertices.reserve(36);

		for (const auto& position : positions)
		{
			vertices.push_back({ position, white, noNormal, noUV });
		}

		return vertices;
	}

	template<typename T>
	OnyxRendering::Resources::AShader* AcquireShader(OnyxCore::Managers::ShaderManager& p_shaderManager, const std::string& p_path, const std::string& p_id)
	{
		if constexpr (OnyxRendering::Driver::GetBackend() == OnyxRendering::RHI::EBackendType::OpenGL)
		{
			return p_shaderManager.LoadResource(p_path);
		}
		else
		{
			return p_shaderManager.CreateShader<T>(p_id);
		}
	}
}

Game::SceneSystem::WorldScene::WorldScene() : AScene("WorldScene")
{
}

void Game::SceneSystem::WorldScene::Load()
{
	GetCamera()->SetFov(70.0f);
	GetCamera()->SetNear(0.1f);
	GetCamera()->SetFar(500.0f);
	GetCamera()->SetClearColor(glm::vec3(0.53f, 0.81f, 0.98f));

	m_cameraController->SetPosition(glm::vec3(8.0f, 135.0f, 8.0f));
	m_cameraController->SetRotation(glm::quat(glm::vec3(0.0f)));

	m_cameraController->SetSpeed(70.0f);

	m_world.Initialize();

	m_flatNormalTexture = OnyxRendering::Resources::Loaders::TextureLoader::CreatePixel(128, 128, 255, 255);

	InitializeMaterials();

	SetupSkybox();
	//SetupSponza();
	//SetupHelmet();
}

void Game::SceneSystem::WorldScene::InitializeMaterials()
{
	OnyxCore::Managers::ShaderManager& shaderManager = OnyxCore::Global::ServiceLocator::Get<OnyxCore::Managers::ShaderManager>();

	m_unlitMaterial.SetShader(AcquireShader<Game::Resources::Shaders::UnlitShader>(shaderManager, ":Shaders/Unlit.glsl", "Unlit"));
	//m_unlitMaterial.SetBackFaceCulling(false);
	m_unlitMaterial.SetUniform("uDiffuseColor", glm::vec3(1.0f));

	m_lambertMaterial.SetShader(AcquireShader<Game::Resources::Shaders::LambertShader>(shaderManager, ":Shaders/Lambert.glsl", "Lambert"));
	//m_lambertMaterial.SetBackFaceCulling(false);
	m_lambertMaterial.SetUniform("uDiffuseColor", glm::vec3(1.0f));

	m_standardMaterial.SetShader(AcquireShader<Game::Resources::Shaders::StandardShader>(shaderManager, ":Shaders/Standard.glsl", "Standard"));
	//m_standardMaterial.SetBackFaceCulling(false);
	m_standardMaterial.SetUniform("uAlbedo", glm::vec3(1.0f));
	m_standardMaterial.SetUniform("uMetallic", 0.0f);
	m_standardMaterial.SetUniform("uRoughness", 0.5f);
	m_standardMaterial.SetUniform("uNormal", m_flatNormalTexture);
}

void Game::SceneSystem::WorldScene::Unload()
{
	m_world.Shutdown();

	OnyxRendering::Resources::Loaders::TextureLoader::Destroy(m_flatNormalTexture);
}

void Game::SceneSystem::WorldScene::SetupSkybox()
{
	const std::array<std::string, 6> faces =
	{
		"Textures/Skybox/px.png",
		"Textures/Skybox/nx.png",
		"Textures/Skybox/py.png",
		"Textures/Skybox/ny.png",
		"Textures/Skybox/pz.png",
		"Textures/Skybox/nz.png"
	};

	m_skyboxCubemap = OnyxCore::Global::ServiceLocator::Get<OnyxCore::Managers::TextureManager>().LoadCubemap(
		faces,
		OnyxRendering::Settings::ETextureFilteringMode::LINEAR,
		OnyxRendering::Settings::ETextureFilteringMode::LINEAR,
		OnyxRendering::Settings::EWrapMode::CLAMP_TO_EDGE,
		OnyxRendering::Settings::EWrapMode::CLAMP_TO_EDGE,
		false
	);

	if constexpr (OnyxRendering::Driver::GetBackend() == OnyxRendering::RHI::EBackendType::OpenGL)
	{
		m_skyboxShader = OnyxCore::Global::ServiceLocator::Get<OnyxCore::Managers::ShaderManager>().LoadResource(":Shaders/Skybox.glsl");
	}
	else
	{
		m_skyboxShader = OnyxCore::Global::ServiceLocator::Get<OnyxCore::Managers::ShaderManager>().CreateShader<Game::Resources::Shaders::SkyboxShader>("Skybox");
	}

	m_skyboxMaterial = OnyxCore::Global::ServiceLocator::Get<OnyxCore::Managers::MaterialManager>().CreateMaterial("Skybox");
	m_skyboxMaterial->SetShader(m_skyboxShader);
	m_skyboxMaterial->SetBlendable(false);
	m_skyboxMaterial->SetDepthTest(false);
	m_skyboxMaterial->SetDepthWriting(false);
	m_skyboxMaterial->SetBackFaceCulling(false);
	m_skyboxMaterial->SetFrontFaceCulling(false);
	m_skyboxMaterial->SetDrawOrder(100);
	m_skyboxMaterial->SetUniform("uSkybox", m_skyboxCubemap);

	std::vector<OnyxRendering::Resources::Mesh*> skyboxMeshes;
	skyboxMeshes.push_back(new OnyxRendering::Resources::Mesh(BuildSkyboxCube(), std::vector<uint32_t>{}));
	m_skyboxModel = std::make_unique<OnyxRendering::Resources::Model>(std::move(skyboxMeshes));

	OnyxCore::ECS::Entity& skybox = CreateEntity("Skybox");

	OnyxCore::ECS::Components::CModelRenderer& modelRenderer = skybox.AddComponent<OnyxCore::ECS::Components::CModelRenderer>();
	modelRenderer.SetModel(m_skyboxModel.get());
	modelRenderer.SetFrustumBehaviour(OnyxCore::ECS::Components::CModelRenderer::EFrustumBehaviour::DISABLED);

	OnyxCore::ECS::Components::CMaterialRenderer& materialRenderer = skybox.AddComponent<OnyxCore::ECS::Components::CMaterialRenderer>();
	materialRenderer.SetMaterialAtIndex(0, *m_skyboxMaterial);

	m_skyboxEntity = &skybox;
}

void Game::SceneSystem::WorldScene::SetupSponza()
{
	m_sponzaModel = OnyxCore::Global::ServiceLocator::Get<OnyxCore::Managers::ModelManager>().LoadResource("Models/Sponza/sponza.obj");

	if (!m_sponzaModel)
	{
		return;
	}

	OnyxCore::ECS::Entity& sponza = CreateEntity("Sponza");

	OnyxCore::ECS::Components::CModelRenderer& modelRenderer = sponza.AddComponent<OnyxCore::ECS::Components::CModelRenderer>();
	modelRenderer.SetModel(m_sponzaModel);

	OnyxCore::ECS::Components::CMaterialRenderer& materialRenderer = sponza.AddComponent<OnyxCore::ECS::Components::CMaterialRenderer>();

	OnyxCore::Global::ServiceLocator::Get<OnyxCore::Managers::MaterialManager>().GenerateModelMaterials(*m_sponzaModel, materialRenderer, m_unlitMaterial.GetShader(), m_flatNormalTexture);

	sponza.Transform.SetLocalScale(glm::vec3(0.05f));
	sponza.Transform.SetLocalPosition(glm::vec3(8.0f, 42.0f, 8.0f));
}

void Game::SceneSystem::WorldScene::SetupHelmet()
{
	m_helmetModel = OnyxCore::Global::ServiceLocator::Get<OnyxCore::Managers::ModelManager>().LoadResource("Models/DamagedHelmet/wavefront/DamagedHelmet.obj");

	if (!m_helmetModel)
	{
		return;
	}

	OnyxCore::ECS::Entity& helmet = CreateEntity("DamagedHelmet");

	OnyxCore::ECS::Components::CModelRenderer& modelRenderer = helmet.AddComponent<OnyxCore::ECS::Components::CModelRenderer>();
	modelRenderer.SetModel(m_helmetModel);

	OnyxCore::ECS::Components::CMaterialRenderer& materialRenderer = helmet.AddComponent<OnyxCore::ECS::Components::CMaterialRenderer>();

	OnyxCore::Global::ServiceLocator::Get<OnyxCore::Managers::MaterialManager>().GenerateModelMaterials(*m_helmetModel, materialRenderer, m_standardMaterial.GetShader(), m_flatNormalTexture);

	helmet.Transform.SetLocalScale(glm::vec3(3.0f));
	helmet.Transform.SetLocalPosition(glm::vec3(8.0f, 45.0f, 0.0f));
}

void Game::SceneSystem::WorldScene::OnUpdate(float p_deltaTime)
{
	m_cameraController->HandleInputs(p_deltaTime);
	m_world.Update(GetCameraPosition().x, GetCameraPosition().z, Game::Core::World::Settings::RENDER_DISTANCE);

	UpdateChunkMeshes();
	UpdateLookHit();
	HandleBlockInteraction();

	if (m_skyboxEntity)
	{
		m_skyboxEntity->Transform.SetLocalPosition(GetCameraPosition());
	}
}

void Game::SceneSystem::WorldScene::UpdateLookHit()
{
	const glm::vec3 forward = GetCameraRotation() * glm::vec3(0.0f, 0.0f, 1.0f);
	m_lookHitValid = m_world.Raycast(GetCameraPosition(), forward, ReachDistance, m_lookHit);
}

void Game::SceneSystem::WorldScene::HandleBlockInteraction()
{
	if (!m_lookHitValid)
	{
		return;
	}

	auto& inputManager = OnyxCore::Global::ServiceLocator::Get<OnyxWindowing::Inputs::InputManager>();

	if (inputManager.GetMouseButtonState(OnyxWindowing::Inputs::EMouseButton::MOUSE_BUTTON_LEFT) == OnyxWindowing::Inputs::EMouseButtonState::MOUSE_DOWN)
	{
		m_world.SetBlock(m_lookHit.BlockPosition.x, m_lookHit.BlockPosition.y, m_lookHit.BlockPosition.z, Core::Blocks::EBlockType::AIR);

		return;
	}

	if (inputManager.GetMouseButtonState(OnyxWindowing::Inputs::EMouseButton::MOUSE_BUTTON_RIGHT) == OnyxWindowing::Inputs::EMouseButtonState::MOUSE_DOWN)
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

	const int playerCX = static_cast<int>(std::floor(GetCameraPosition().x / Game::Core::World::Settings::CHUNK_SIZE));
	const int playerCZ = static_cast<int>(std::floor(GetCameraPosition().z / Game::Core::World::Settings::CHUNK_SIZE));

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
