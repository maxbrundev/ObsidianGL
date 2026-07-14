#pragma once

#include <string>

#include "OnyxUI/Widgets/AWidget.h"

namespace OnyxUI::Widgets
{
	class SeparatorText : public AWidget
	{
	public:
		SeparatorText(const std::string& p_label = "");
		virtual ~SeparatorText() override = default;

	protected:
		void DrawImplementation() override;

	public:
		std::string Label;
	};
}
