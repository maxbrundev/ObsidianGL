#pragma once

#include "OnyxCore/ECS/Components/AComponent.h"

namespace OnyxRendering::Resources
{
	class Model;
}

namespace OnyxCore::ECS::Components
{
	class CModelRenderer : public AComponent
	{
	public:
		enum class EFrustumBehaviour
		{
			DISABLED,
			MESH_BOUNDS
		};

		CModelRenderer(ECS::Entity& p_owner) : AComponent(p_owner) {}

		void SetModel(OnyxRendering::Resources::Model* p_model) { m_model = p_model; }
		OnyxRendering::Resources::Model* GetModel() const { return m_model; }

		void SetFrustumBehaviour(EFrustumBehaviour p_behaviour) { m_frustumBehaviour = p_behaviour; }
		EFrustumBehaviour GetFrustumBehaviour() const { return m_frustumBehaviour; }

	private:
		OnyxRendering::Resources::Model* m_model = nullptr;
		EFrustumBehaviour m_frustumBehaviour = EFrustumBehaviour::MESH_BOUNDS;
	};
}
