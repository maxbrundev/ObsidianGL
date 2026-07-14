#pragma once

#include <cstddef>

namespace ObsidianGL::Shading
{
	template<typename T>
	struct Span
	{
		const T* Data = nullptr;
		size_t Count = 0;

		size_t Size() const { return Count; }
		const T& operator[](size_t p_index) const { return Data[p_index]; }
	};

	template<typename T>
	Span<T> MakeSpan(const void* p_data, uint32_t p_count)
	{
		return { static_cast<const T*>(p_data), p_count };
	}
}
