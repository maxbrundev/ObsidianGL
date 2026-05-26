#include "OnyxEngine/SceneSystem/SceneManager.h"

OnyxEngine::SceneSystem::SceneManager::~SceneManager()
{
	UnloadCurrentScene();
}

void OnyxEngine::SceneSystem::SceneManager::LoadScene(AScene* p_scene)
{
	UnloadCurrentScene();
	m_currentScene = p_scene;

	if (m_currentScene)
	{
		m_currentScene->Load();
	}
}

void OnyxEngine::SceneSystem::SceneManager::UnloadCurrentScene()
{
	if (m_currentScene)
	{
		m_currentScene->Unload();
		m_currentScene = nullptr;
	}
}

bool OnyxEngine::SceneSystem::SceneManager::HasCurrentScene() const
{
	return m_currentScene != nullptr;
}

OnyxEngine::SceneSystem::AScene* OnyxEngine::SceneSystem::SceneManager::GetCurrentScene() const
{
	return m_currentScene;
}
