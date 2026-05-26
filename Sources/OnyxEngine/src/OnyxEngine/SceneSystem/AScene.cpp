#include "OnyxEngine/SceneSystem/AScene.h"

OnyxEngine::SceneSystem::AScene::AScene(const std::string& p_name) :
Name(p_name),
m_cameraController(m_camera, m_cameraPosition, m_cameraRotation)
{
}

OnyxEngine::SceneSystem::AScene::~AScene() = default;
