#pragma once

#include <functional>
#include <map>

#include "OnyxEngine/Entities/Drawable.h"
#include "OnyxEngine/Rendering/Renderer.h"
#include "OnyxEngine/API/Export.h"

namespace OnyxEngine::Data
{
	class Frustum;
}

namespace OnyxEngine::Resources
{
	class Material;
}

namespace OnyxEngine::SceneSystem
{
	class AScene;
}

namespace OnyxEngine::Rendering
{
	struct SceneDescriptor
	{
		SceneSystem::AScene* Scene = nullptr;
		Resources::Material* OverrideMaterial = nullptr;
		Resources::Material* FallbackMaterial = nullptr;
	};

	class ONYXENGINE_API SceneRenderer : public Renderer
	{
	public:
		using OpaqueDrawables = std::multimap<float, Entities::Drawable, std::less<float>>;
		using TransparentDrawables = std::multimap<float, Entities::Drawable, std::greater<float>>;

		struct SceneDrawables
		{
			OpaqueDrawables Opaques;
			TransparentDrawables Transparents;
		};

		SceneRenderer(Driver& p_driver, Context::IDisplay& p_display);

		void DrawFrame(SceneSystem::AScene* p_scene) override;

		SceneDescriptor& GetSceneDescriptor() { return m_sceneDescriptor; }
		const SceneDrawables& GetSceneDrawables() const { return m_sceneDrawables; }

	private:
		SceneDrawables ParseScene(const SceneDescriptor& p_descriptor);

		SceneDescriptor m_sceneDescriptor;
		SceneDrawables m_sceneDrawables;
	};
}
