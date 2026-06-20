#include "OnyxEngine/UI/Widgets/AWidget.h"

#include "OnyxEngine/ImGUI/imgui.h"

uint64_t OnyxEngine::UI::Widgets::AWidget::WIDGET_ID_INCREMENT = 0;

OnyxEngine::UI::Widgets::AWidget::AWidget()
{
	m_widgetID = "##" + std::to_string(WIDGET_ID_INCREMENT++);
}

void OnyxEngine::UI::Widgets::AWidget::Draw()
{
	if (Enabled)
	{
		if (Disabled)
		{
			ImGui::BeginDisabled();
		}

		DrawImplementation();

		if (!Tooltip.empty() && ImGui::IsItemHovered(ImGuiHoveredFlags_AllowWhenDisabled))
		{
			ImGui::SetTooltip("%s", Tooltip.c_str());
		}

		if (Disabled)
		{
			ImGui::EndDisabled();
		}

		ExecuteBehaviors();

		if (!LineBreak)
		{
			ImGui::SameLine();
		}
	}
}

void OnyxEngine::UI::Widgets::AWidget::LinkTo(const AWidget& p_widget)
{
	m_widgetID = p_widget.m_widgetID;
}

void OnyxEngine::UI::Widgets::AWidget::Destroy()
{
	m_destroyed = true;
}

bool OnyxEngine::UI::Widgets::AWidget::IsDestroyed() const
{
	return m_destroyed;
}

void OnyxEngine::UI::Widgets::AWidget::SetParent(WidgetContainer* p_parent)
{
	m_parent = p_parent;
}

bool OnyxEngine::UI::Widgets::AWidget::HasParent() const
{
	return m_parent != nullptr;
}

OnyxEngine::UI::Widgets::WidgetContainer* OnyxEngine::UI::Widgets::AWidget::GetParent() const
{
	return m_parent;
}

void OnyxEngine::UI::Widgets::AWidget::AddBehavior(std::function<void()> p_behavior)
{
	m_behaviors.push_back(p_behavior);
}

void OnyxEngine::UI::Widgets::AWidget::ExecuteBehaviors()
{
	for (auto& behavior : m_behaviors)
	{
		behavior();
	}
}
