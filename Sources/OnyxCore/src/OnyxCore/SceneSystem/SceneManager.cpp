#include "OnyxCore/SceneSystem/SceneManager.h"

OnyxCore::SceneSystem::SceneManager::~SceneManager()
{
	UnloadCurrentScene();
}

void OnyxCore::SceneSystem::SceneManager::LoadScene(AScene* p_scene)
{
	UnloadCurrentScene();
	m_currentScene = p_scene;

	if (m_currentScene)
	{
		m_currentScene->Load();
	}
}

void OnyxCore::SceneSystem::SceneManager::UnloadCurrentScene()
{
	if (m_currentScene)
	{
		m_currentScene->Unload();
		m_currentScene = nullptr;
	}
}

bool OnyxCore::SceneSystem::SceneManager::HasCurrentScene() const
{
	return m_currentScene != nullptr;
}

OnyxCore::SceneSystem::AScene* OnyxCore::SceneSystem::SceneManager::GetCurrentScene() const
{
	return m_currentScene;
}
