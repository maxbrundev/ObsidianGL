#pragma once

#include <memory>
#include <string>
#include <typeindex>
#include <unordered_map>
#include <map>

#include "OnyxEngine/Context/IDisplay.h"
#include "OnyxEngine/Rendering/ARenderer.h"
#include "OnyxEngine/Rendering/Features/ARenderFeature.h"
#include "OnyxEngine/Rendering/Passes/ARenderPass.h"
#include "OnyxEngine/API/Export.h"

namespace OnyxEngine::Rendering
{
	template<typename T>
	concept RenderFeature = std::is_base_of_v<Features::ARenderFeature, T>;

	template<typename T>
	concept RenderPass = std::is_base_of_v<Passes::ARenderPass, T>;

	class ONYXENGINE_API Renderer : public ARenderer
	{
	public:
		Renderer(Driver& p_driver, Context::IDisplay& p_display);
		~Renderer() override = default;

		Renderer(const Renderer&) = delete;
		Renderer& operator=(const Renderer&) = delete;

		void BeginFrame(const FrameInfo& p_frameDescriptor) override;
		void DrawFrame(SceneSystem::AScene* p_scene) override;
		void EndFrame() override;
		void Draw(Data::PipelineState p_pso, const Entities::Drawable& p_drawable) override;

		void DisplayCompose() const;
		void DisplayPresent() const;
		void DisplayClear() const;

		template<RenderFeature T, typename ... Args>
		T& AddFeature(Args&&... p_args);

		template<RenderFeature T>
		bool RemoveFeature();

		template<RenderFeature T>
		T& GetFeature() const;

		template<RenderFeature T>
		bool HasFeature() const;

		template<RenderPass T, typename ... Args>
		T& AddPass(const std::string& p_name, uint32_t p_order, Args&&... p_args);

		template<RenderPass T>
		T& GetPass(const std::string& p_name) const;

	private:
		Context::IDisplay& m_display;

		std::unordered_map<std::type_index, std::unique_ptr<Features::ARenderFeature>> m_features;
		std::multimap<uint32_t, std::pair<std::string, std::unique_ptr<Passes::ARenderPass>>> m_passes;
	};
}

#include "OnyxEngine/Rendering/Renderer.inl"
