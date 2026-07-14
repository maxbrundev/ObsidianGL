#include "OnyxCore/ECS/Entity.h"

#include <algorithm>

OnyxCore::ECS::Entity::Entity(int64_t p_id, const std::string& p_name) :
m_name(p_name),
m_id(p_id),
Transform(AddComponent<Components::CTransform>())
{
}

OnyxCore::ECS::Entity::~Entity()
{
	for (auto& entry : m_components)
	{
		entry.second->OnDestroy();
	}
}

void OnyxCore::ECS::Entity::SetActive(bool p_active)
{
	m_active = p_active;
}

bool OnyxCore::ECS::Entity::IsActive() const
{
	return m_active && (m_parent ? m_parent->IsActive() : true);
}

void OnyxCore::ECS::Entity::SetParent(Entity& p_parent)
{
	DetachFromParent();

	m_parent = &p_parent;
	p_parent.m_children.push_back(this);

	Transform.SetParent(p_parent.Transform);
}

void OnyxCore::ECS::Entity::DetachFromParent()
{
	if (m_parent)
	{
		std::vector<Entity*>& siblings = m_parent->m_children;
		siblings.erase(std::remove(siblings.begin(), siblings.end(), this), siblings.end());

		m_parent = nullptr;

		Transform.RemoveParent();
	}
}

void OnyxCore::ECS::Entity::OnUpdate(float p_deltaTime)
{
	if (!IsActive())
	{
		return;
	}

	for (auto& entry : m_components)
	{
		entry.second->OnUpdate(p_deltaTime);
	}
}
