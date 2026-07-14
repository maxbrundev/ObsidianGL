#pragma once

#include "OnyxUI/Widgets/Text.h"

namespace OnyxUI::Widgets
{
	class TextDisabled : public Text
	{
	public:
		TextDisabled(const std::string& p_content = "");
		virtual ~TextDisabled() override = default;

	protected:
		void DrawImplementation() override;
	};
}
