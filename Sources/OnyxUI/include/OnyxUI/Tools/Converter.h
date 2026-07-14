#pragma once

#include "imgui.h"
#include "OnyxRendering/Data/Color.h"

#include <glm/glm.hpp>

namespace OnyxUI::Tools
{
	class Converter
	{
	public:
		Converter() = delete;

		static ImVec4 ToImVec4(const OnyxRendering::Data::Color& p_value);
		static OnyxRendering::Data::Color ToColor(const ImVec4& p_value);
		static ImVec2 ToImVec2(const glm::vec2& p_value);
		static glm::vec2 ToVec2(const ImVec2& p_value);
	};
}