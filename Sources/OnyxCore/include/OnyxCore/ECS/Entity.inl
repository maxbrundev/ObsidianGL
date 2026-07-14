#pragma once

#include "OnyxCore/ECS/Entity.h"

namespace OnyxCore::ECS
{
	template<typename T, typename ... Args>
	T& Entity::AddComponent(Args&&... p_args)
	{
		static_assert(std::is_base_of_v<Components::AComponent, T>, "T must derive from AComponent");

		const std::type_index typeIndex(typeid(T));

		auto it = m_components.find(typeIndex);

		if (it != m_components.end())
		{
			return *static_cast<T*>(it->second.get());
		}

		auto component = std::make_unique<T>(*this, std::forward<Args>(p_args)...);
		T& instance = *component;

		m_components.emplace(typeIndex, std::move(component));

		ComponentAddedEvent.Invoke(instance);

		return instance;
	}

	template<typename T>
	bool Entity::RemoveComponent()
	{
		static_assert(std::is_base_of_v<Components::AComponent, T>, "T must derive from AComponent");
		static_assert(!std::is_same_v<Components::CTransform, T>, "Cannot remove the CTransform from an entity");

		auto it = m_components.find(typeid(T));

		if (it == m_components.end())
		{
			return false;
		}

		ComponentRemovedEvent.Invoke(*it->second);
		it->second->OnDestroy();
		m_components.erase(it);

		return true;
	}

	template<typename T>
	T* Entity::GetComponent() const
	{
		static_assert(std::is_base_of_v<Components::AComponent, T>, "T must derive from AComponent");

		auto it = m_components.find(typeid(T));

		if (it != m_components.end())
		{
			return static_cast<T*>(it->second.get());
		}

		return nullptr;
	}
}
