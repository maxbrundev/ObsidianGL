#pragma once

#include "OnyxEngine/UI/UIIL/IBackend.h"

namespace OnyxEngine::UI::UIIL
{
	class SDL3GLBackend final : public IBackend
	{
	public:
		explicit SDL3GLBackend(void* p_window, void* p_glContext = nullptr);

		bool Initialize() override;
		void Shutdown() override;
		void NewFrame() override;
		void RenderDrawData() override;
		void ProcessEvent(const void* p_event) override;

	private:
		void* m_window;
		void* m_glContext;
	};
}
