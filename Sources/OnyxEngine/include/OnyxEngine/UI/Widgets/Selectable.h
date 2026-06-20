#pragma once

#include <string>

#include "OnyxEngine/Eventing/Event.h"

#include "OnyxEngine/UI/Widgets/DataWidget.h"

namespace OnyxEngine::UI::Widgets
{
	class Selectable : public DataWidget<bool>
	{
	public:
		Selectable(const std::string& p_label = "", bool p_selected = false, bool p_disabled = false);
		virtual ~Selectable() override = default;

	protected:
		void DrawImplementation() override;

	public:
		std::string Label;
		bool Selected;

		Eventing::Event<> ClickedEvent;
	};
}