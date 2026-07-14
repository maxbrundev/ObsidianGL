#pragma once

#include <array>
#include <cstdint>

#include "OnyxRendering/Resources/Material.h"
#include "OnyxCore/ECS/Components/AComponent.h"

namespace OnyxCore::ECS::Components
{
	class CMaterialRenderer : public AComponent
	{
	public:
		static constexpr uint8_t MAX_MATERIAL_COUNT = 0xFF;

		using MaterialList = std::array<OnyxRendering::Resources::Material*, MAX_MATERIAL_COUNT>;

		CMaterialRenderer(ECS::Entity& p_owner) : AComponent(p_owner) {}

		void FillWithMaterial(OnyxRendering::Resources::Material& p_material) { m_materials.fill(&p_material); }
		void SetMaterialAtIndex(uint8_t p_index, OnyxRendering::Resources::Material& p_material) { m_materials[p_index] = &p_material; }
		OnyxRendering::Resources::Material* GetMaterialAtIndex(uint8_t p_index) const { return m_materials[p_index]; }
		void RemoveMaterialAtIndex(uint8_t p_index) { m_materials[p_index] = nullptr; }
		void RemoveAllMaterials() { m_materials.fill(nullptr); }

		const MaterialList& GetMaterials() const { return m_materials; }

	private:
		MaterialList m_materials{};
	};
}
