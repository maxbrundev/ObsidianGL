#pragma once

#include <glm/vec3.hpp>

#include "OnyxRendering/Entities/Camera.h"
#include "OnyxCore/ECS/Entity.h"
#include "OnyxCore/ECS/Components/AComponent.h"

namespace OnyxCore::ECS::Components
{
	class CCamera : public AComponent
	{
	public:
		CCamera(ECS::Entity& p_owner) : AComponent(p_owner), m_camera(p_owner.Transform.GetTransform())
		{
			m_camera.SetClearColor({ 0.1921569f, 0.3019608f, 0.4745098f });
		}

		void SetFov(float p_value) { m_camera.SetFov(p_value); }
		void SetSize(float p_value) { m_camera.SetSize(p_value); }
		void SetNear(float p_value) { m_camera.SetNear(p_value); }
		void SetFar(float p_value) { m_camera.SetFar(p_value); }
		void SetClearColor(const glm::vec3& p_clearColor) { m_camera.SetClearColor(p_clearColor); }
		void SetProjectionMode(OnyxRendering::Settings::EProjectionMode p_projectionMode) { m_camera.SetProjectionMode(p_projectionMode); }

		float GetFov() const { return m_camera.GetFov(); }
		float GetSize() const { return m_camera.GetSize(); }
		float GetNear() const { return m_camera.GetNear(); }
		float GetFar() const { return m_camera.GetFar(); }
		OnyxRendering::Settings::EProjectionMode GetProjectionMode() const { return m_camera.GetProjectionMode(); }

		OnyxRendering::Entities::Camera& GetCamera() { return m_camera; }

	private:
		OnyxRendering::Entities::Camera m_camera;
	};
}
