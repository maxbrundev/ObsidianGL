#pragma once

#include <glm/vec3.hpp>
#include <glm/mat4x4.hpp>
#include <glm/gtc/quaternion.hpp>

#include "OnyxMaths/Transform.h"
#include "OnyxCore/ECS/Components/AComponent.h"

namespace OnyxCore::ECS::Components
{
	class CTransform : public AComponent
	{
	public:
		CTransform(ECS::Entity& p_owner, glm::vec3 p_localPosition = glm::vec3(0.0f), glm::quat p_localRotation = glm::identity<glm::quat>(), glm::vec3 p_localScale = glm::vec3(1.0f)) :
		AComponent(p_owner),
		m_transform(p_localPosition, p_localRotation, p_localScale)
		{
		}

		void SetParent(CTransform& p_parent) { m_transform.SetParent(p_parent.m_transform); }
		bool RemoveParent() { return m_transform.RemoveParent(); }
		bool HasParent() const { return m_transform.HasParent(); }

		void SetLocalPosition(glm::vec3 p_position) { m_transform.SetLocalPosition(p_position); }
		void SetLocalRotation(glm::quat p_rotation) { m_transform.SetLocalRotation(p_rotation); }
		void SetLocalScale(glm::vec3 p_scale) { m_transform.SetLocalScale(p_scale); }
		void SetWorldPosition(glm::vec3 p_position) { m_transform.SetWorldPosition(p_position); }
		void SetWorldRotation(glm::quat p_rotation) { m_transform.SetWorldRotation(p_rotation); }
		void SetWorldScale(glm::vec3 p_scale) { m_transform.SetWorldScale(p_scale); }

		const glm::vec3& GetLocalPosition() const { return m_transform.GetLocalPosition(); }
		const glm::quat& GetLocalRotation() const { return m_transform.GetLocalRotation(); }
		const glm::vec3& GetLocalScale() const { return m_transform.GetLocalScale(); }
		const glm::vec3& GetWorldPosition() const { return m_transform.GetWorldPosition(); }
		const glm::quat& GetWorldRotation() const { return m_transform.GetWorldRotation(); }
		const glm::vec3& GetWorldScale() const { return m_transform.GetWorldScale(); }
		const glm::mat4& GetLocalMatrix() const { return m_transform.GetLocalMatrix(); }
		const glm::mat4& GetWorldMatrix() const { return m_transform.GetWorldMatrix(); }

		glm::vec3 GetWorldForward() const { return m_transform.GetWorldForward(); }
		glm::vec3 GetWorldUp() const { return m_transform.GetWorldUp(); }
		glm::vec3 GetWorldRight() const { return m_transform.GetWorldRight(); }
		glm::vec3 GetLocalForward() const { return m_transform.GetLocalForward(); }
		glm::vec3 GetLocalUp() const { return m_transform.GetLocalUp(); }
		glm::vec3 GetLocalRight() const { return m_transform.GetLocalRight(); }

		OnyxMaths::Transform& GetTransform() { return m_transform; }

	private:
		OnyxMaths::Transform m_transform;
	};
}
