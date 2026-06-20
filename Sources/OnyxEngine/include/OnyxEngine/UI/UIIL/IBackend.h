#pragma once

namespace OnyxEngine::UI::UIIL
{
	class IBackend
	{
	public:
		virtual ~IBackend() = default;

		virtual bool Initialize() = 0;

		virtual void Shutdown() = 0;

		virtual void NewFrame() = 0;

		virtual void RenderDrawData() = 0;

		virtual void ProcessEvent(const void* p_event) = 0;
	};
}
