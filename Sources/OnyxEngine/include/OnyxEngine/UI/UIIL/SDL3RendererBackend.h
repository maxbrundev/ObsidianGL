#pragma once

#include "OnyxEngine/UI/UIIL/IBackend.h"

namespace OnyxEngine::UI::UIIL
{
	class SDL3RendererBackend final : public IBackend
	{
	public:
		SDL3RendererBackend(void* p_window, void* p_renderer);

		bool Initialize() override;
		void Shutdown() override;
		void NewFrame() override;
		void RenderDrawData() override;
		void ProcessEvent(const void* p_event) override;

	private:
		void* m_window;
		void* m_renderer;
	};
}
