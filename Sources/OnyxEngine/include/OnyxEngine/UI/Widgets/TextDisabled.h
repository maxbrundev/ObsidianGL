#pragma once

#include "OnyxEngine/UI/Widgets/Text.h"

namespace OnyxEngine::UI::Widgets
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
