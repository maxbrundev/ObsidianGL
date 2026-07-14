#pragma once

#include <cstdint>
#include <memory>
#include <string>
#include <type_traits>
#include <typeindex>
#include <unordered_map>
#include <utility>
#include <vector>

#include "OnyxTools/Eventing/Event.h"
#include "OnyxCore/ECS/Components/AComponent.h"
#include "OnyxCore/ECS/Components/CTransform.h"

namespace OnyxCore::ECS
{
	class Entity
	{
	public:
		Entity(int64_t p_id, const std::string& p_name);
		~Entity();

		Entity(const Entity& p_other) = delete;
		Entity& operator=(const Entity& p_other) = delete;

		const std::string& GetName() const { return m_name; }
		void SetName(const std::string& p_name) { m_name = p_name; }

		int64_t GetID() const { return m_id; }

		void SetActive(bool p_active);
		bool IsSelfActive() const { return m_active; }
		bool IsActive() const;

		void SetParent(Entity& p_parent);
		void DetachFromParent();
		bool HasParent() const { return m_parent != nullptr; }
		Entity* GetParent() const { return m_parent; }
		std::vector<Entity*>& GetChildren() { return m_children; }

		void MarkAsDestroy() { m_destroyed = true; }
		bool IsAlive() const { return !m_destroyed; }

		void OnUpdate(float p_deltaTime);

		template<typename T, typename ... Args>
		T& AddComponent(Args&&... p_args);

		template<typename T>
		bool RemoveComponent();

		template<typename T>
		T* GetComponent() const;

	public:
		OnyxTools::Eventing::Event<Components::AComponent&> ComponentAddedEvent;
		OnyxTools::Eventing::Event<Components::AComponent&> ComponentRemovedEvent;

	private:
		std::string m_name;
		int64_t m_id;
		bool m_active = true;
		bool m_destroyed = false;

		Entity* m_parent = nullptr;
		std::vector<Entity*> m_children;

		std::unordered_map<std::type_index, std::unique_ptr<Components::AComponent>> m_components;

	public:
		Components::CTransform& Transform;
	};
}

#include "OnyxCore/ECS/Entity.inl"
