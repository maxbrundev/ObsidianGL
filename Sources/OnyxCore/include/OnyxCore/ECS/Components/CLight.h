#pragma once

#include <glm/vec3.hpp>

#include "OnyxRendering/Entities/Light.h"
#include "OnyxCore/ECS/Entity.h"
#include "OnyxCore/ECS/Components/AComponent.h"

namespace OnyxCore::ECS::Components
{
	class CLight : public AComponent
	{
	public:
		CLight(ECS::Entity& p_owner) : AComponent(p_owner), m_light(p_owner.Transform.GetTransform())
		{
		}

		OnyxRendering::Entities::Light& GetLight() { return m_light; }

		const glm::vec3& GetColor() const { return m_light.Color; }
		float GetIntensity() const { return m_light.Intensity; }
		OnyxRendering::Settings::ELightType GetType() const { return m_light.Type; }

		void SetColor(const glm::vec3& p_color) { m_light.Color = p_color; }
		void SetIntensity(float p_intensity) { m_light.Intensity = p_intensity; }
		void SetType(OnyxRendering::Settings::ELightType p_type) { m_light.Type = p_type; }

	private:
		OnyxRendering::Entities::Light m_light;
	};
}
