#pragma once

#include <glm/glm.hpp>

#include "OnyxEngine/UI/Widgets/AWidget.h"

namespace OnyxEngine::UI::Widgets
{
	class Dummy : public AWidget
	{
	public:
		Dummy(const glm::vec2& p_size = glm::vec2(0.0f, 0.0f));
		virtual ~Dummy() override = default;

	protected:
		void DrawImplementation() override;

	public:
		glm::vec2 Size;
	};
}
