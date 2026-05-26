#pragma once

#include <cstdint>
#include <vector>

namespace ObsidianGL
{
	template<typename T>
	class ResourcePool
	{
	public:
		ResourcePool() = default;

		~ResourcePool()
		{
			for (auto* resource : m_resources)
			{
				delete resource;
			}
		}

		ResourcePool(const ResourcePool&) = delete;
		ResourcePool& operator=(const ResourcePool&) = delete;

		uint32_t Create()
		{
			uint32_t id;

			if (!m_freeList.empty())
			{
				id = m_freeList.back();
				m_freeList.pop_back();

				if (!m_resources[id])
				{
					m_resources[id] = new T();
				}
			}
			else
			{
				id = m_nextId++;

				if (id >= m_resources.size())
				{
					m_resources.resize(id + 1, nullptr);
				}

				m_resources[id] = new T();
			}

			return id;
		}

		void Delete(uint32_t p_id)
		{
			if (p_id > 0 && p_id < m_resources.size() && m_resources[p_id])
			{
				delete m_resources[p_id];
				m_resources[p_id] = nullptr;
				m_freeList.push_back(p_id);
			}
		}

		T* Get(uint32_t p_id) const
		{
			if (p_id > 0 && p_id < m_resources.size())
			{
				return m_resources[p_id];
			}

			return nullptr;
		}

	private:
		std::vector<T*> m_resources;
		std::vector<uint32_t> m_freeList;
		uint32_t m_nextId = 1;
	};
}