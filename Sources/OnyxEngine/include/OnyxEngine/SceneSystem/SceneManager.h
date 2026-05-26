#pragma once

#include "OnyxEngine/SceneSystem/AScene.h"
#include "OnyxEngine/API/Export.h"

namespace OnyxEngine::SceneSystem
{
	class ONYXENGINE_API SceneManager
	{
	public:
		SceneManager() = default;
		~SceneManager();

		void LoadScene(AScene* p_scene);
		void UnloadCurrentScene();

		bool HasCurrentScene() const;
		AScene* GetCurrentScene() const;

	private:
		AScene* m_currentScene = nullptr;
	};
}
