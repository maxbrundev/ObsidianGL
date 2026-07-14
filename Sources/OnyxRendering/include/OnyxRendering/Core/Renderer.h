#pragma once

#include <memory>
#include <string>
#include <typeindex>
#include <unordered_map>
#include <map>

#include "OnyxRendering/Core/ARenderer.h"
#include "OnyxRendering/Features/ARenderFeature.h"
#include "OnyxRendering/Core/ARenderPass.h"

namespace OnyxRendering::Core
{
	template<typename T>
	concept RenderFeature = std::is_base_of_v<Features::ARenderFeature, T>;

	template<typename T>
	concept RenderPass = std::is_base_of_v<ARenderPass, T>;

	class Renderer : public ARenderer
	{
	public:
		Renderer(OnyxRendering::Driver& p_driver);
		~Renderer() override = default;

		Renderer(const Renderer&) = delete;
		Renderer& operator=(const Renderer&) = delete;

		void BeginFrame(const OnyxRendering::Data::FrameDescriptor& p_frameDescriptor) override;
		void DrawFrame() override;
		void EndFrame() override;
		void Draw(OnyxRendering::Data::PipelineState p_pipelineState, const OnyxRendering::Entities::Drawable& p_drawable) override;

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
		std::unordered_map<std::type_index, std::unique_ptr<Features::ARenderFeature>> m_features;
		std::multimap<uint32_t, std::pair<std::string, std::unique_ptr<ARenderPass>>> m_passes;
	};
}

#include "OnyxRendering/Core/Renderer.inl"
