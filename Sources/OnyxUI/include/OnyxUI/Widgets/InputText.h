#pragma once

#include <string>
#include <vector>

#include "OnyxTools/Eventing/Event.h"

#include "OnyxUI/Widgets/DataWidget.h"

namespace OnyxUI::Widgets
{
	class InputText : public DataWidget<std::string>
	{
	public:
		InputText(const std::string& p_content = "", const std::string& p_label = "");
		virtual ~InputText() override = default;

	protected:
		void DrawImplementation() override;

	public:
		std::string Content;
		std::string Label;
		std::string Hint;
		bool SelectAllOnClick = false;
		int MaxLength = 256;
		float Width = 0.0f;

		OnyxTools::Eventing::Event<std::string> EnterPressedEvent;

	private:
		std::vector<char> m_buffer;
	};
}
