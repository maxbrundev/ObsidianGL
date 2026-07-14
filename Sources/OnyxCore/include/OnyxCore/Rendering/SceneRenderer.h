#pragma once

#include <cstdint>
#include <map>

#include "OnyxWindowing/Context/IDisplay.h"
#include "OnyxRendering/Entities/Drawable.h"
#include "OnyxRendering/Core/Renderer.h"

namespace OnyxRendering::Data
{
	class Frustum;
}

namespace OnyxRendering::Resources
{
	class Material;
}

namespace OnyxMaths
{
	class Transform;
}

namespace OnyxCore::SceneSystem
{
	class AScene;
}

namespace OnyxCore::Rendering
{
	struct SceneDescriptor
	{
		SceneSystem::AScene* Scene = nullptr;
		OnyxRendering::Resources::Material* OverrideMaterial = nullptr;
		OnyxRendering::Resources::Material* FallbackMaterial = nullptr;
	};

	struct OpaqueDrawOrder
	{
		int Order = 0;
		uintptr_t MaterialKey = 0;
		float Distance = 0.0f;

		bool operator<(const OpaqueDrawOrder& p_other) const
		{
			if (Order != p_other.Order)
			{
				return Order < p_other.Order;
			}

			if (MaterialKey != p_other.MaterialKey)
			{
				return MaterialKey < p_other.MaterialKey;
			}

			return Distance < p_other.Distance;
		}
	};

	struct TransparentDrawOrder
	{
		int Order = 0;
		float Distance = 0.0f;

		bool operator<(const TransparentDrawOrder& p_other) const
		{
			if (Order != p_other.Order)
			{
				return Order < p_other.Order;
			}

			return Distance > p_other.Distance;
		}
	};

	class SceneRenderer : public OnyxRendering::Core::Renderer
	{
	public:
		using OpaqueDrawables = std::multimap<OpaqueDrawOrder, OnyxRendering::Entities::Drawable>;
		using TransparentDrawables = std::multimap<TransparentDrawOrder, OnyxRendering::Entities::Drawable>;

		struct SceneDrawables
		{
			OpaqueDrawables Opaques;
			TransparentDrawables Transparents;
		};

		SceneRenderer(OnyxRendering::Driver& p_driver, OnyxWindowing::Context::IDisplay& p_display);

		void DrawScene(SceneSystem::AScene* p_scene);

		void DisplayCompose() const;
		void DisplayPresent() const;
		void DisplayClear() const;

		SceneDescriptor& GetSceneDescriptor() { return m_sceneDescriptor; }
		const SceneDrawables& GetSceneDrawables() const { return m_sceneDrawables; }

	private:
		SceneDrawables ParseScene(const SceneDescriptor& p_descriptor);
		void CollectDrawable(SceneDrawables& p_drawables, OnyxRendering::Resources::IMesh* p_mesh, OnyxRendering::Resources::Material* p_material, OnyxMaths::Transform& p_transform, bool p_frustumCull) const;
		void UploadSceneLights(SceneSystem::AScene* p_scene);

		OnyxWindowing::Context::IDisplay& m_display;
		SceneDescriptor m_sceneDescriptor;
		SceneDrawables m_sceneDrawables;
	};
}
