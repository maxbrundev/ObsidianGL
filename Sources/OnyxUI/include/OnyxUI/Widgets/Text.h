#pragma once

#include <string>

#include "OnyxUI/Widgets/DataWidget.h"

namespace OnyxUI::Widgets
{
	class Text : public DataWidget<std::string>
	{
	public:
		Text(const std::string& p_content = "");
		virtual ~Text() override = default;

	protected:
		virtual void DrawImplementation() override;

	public:
		std::string Content;
	};
}