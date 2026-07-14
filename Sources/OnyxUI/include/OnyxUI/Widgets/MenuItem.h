#pragma once

#include <string>

#include "OnyxTools/Eventing/Event.h"

#include "OnyxUI/Widgets/AWidget.h"
#include "OnyxUI/Widgets/WidgetContainer.h"

namespace OnyxUI::Widgets
{
	class MenuItem : public AWidget, public WidgetContainer
	{
	public:
		MenuItem(const std::string& p_name, const std::string& p_shortcut = "", bool p_checkable = false, bool p_checked = false);
		virtual ~MenuItem() override = default;

		void Draw() override;

	protected:
		void DrawImplementation() override;

	public:
		std::string name;
		std::string shortcut;
		bool checkable;
		bool checked;

		OnyxTools::Eventing::Event<> ClickedEvent;
		OnyxTools::Eventing::Event<bool> ValueChangedEvent;

	private:
		bool m_selected;
		bool m_wasCheckable;
	};
}