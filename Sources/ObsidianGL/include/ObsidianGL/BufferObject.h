#pragma once

#include <cstdint>
#include <cstdlib>
#include <cstring>

namespace ObsidianGL
{
	struct BufferObject
	{
		uint8_t* Data = nullptr;
		uint32_t Size = 0;
		uint32_t Capacity = 0;

		BufferObject() = default;

		~BufferObject()
		{
			std::free(Data);
		}

		BufferObject(const BufferObject&) = delete;
		BufferObject& operator=(const BufferObject&) = delete;

		void SetData(const void* p_data, uint32_t p_size)
		{
			if (p_size > Capacity)
			{
				std::free(Data);
				Capacity = p_size + (p_size / 4);
				Data = static_cast<uint8_t*>(std::malloc(Capacity));
			}

			Size = p_size;
			std::memcpy(Data, p_data, p_size);
		}
	};
}
