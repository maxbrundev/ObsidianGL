#pragma once

#include <string>

#include "OnyxEngine/UI/Widgets/AWidget.h"

namespace OnyxEngine::UI::Widgets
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
