#pragma once

#include <cstdint>
#include <cstring>

#include <glm/vec2.hpp>
#include <glm/vec3.hpp>
#include <glm/vec4.hpp>
#include <glm/mat4x4.hpp>

#include "ObsidianGL/Defines/Defines.h"

namespace ObsidianGL
{
	struct UniformBlock
	{
		float Data[OGL_MAX_UNIFORM_SLOTS][16] = {};
		uint8_t Sizes[OGL_MAX_UNIFORM_SLOTS] = {};

		void Set(uint8_t p_slot, float p_value)
		{
			Data[p_slot][0] = p_value;
			Sizes[p_slot] = 1;
		}

		void Set(uint8_t p_slot, int p_value)
		{
			Data[p_slot][0] = static_cast<float>(p_value);
			Sizes[p_slot] = 1;
		}

		void Set(uint8_t p_slot, const glm::vec2& p_value)
		{
			std::memcpy(Data[p_slot], &p_value, sizeof(glm::vec2));
			Sizes[p_slot] = 2;
		}

		void Set(uint8_t p_slot, const glm::vec3& p_value)
		{
			std::memcpy(Data[p_slot], &p_value, sizeof(glm::vec3));
			Sizes[p_slot] = 3;
		}

		void Set(uint8_t p_slot, const glm::vec4& p_value)
		{
			std::memcpy(Data[p_slot], &p_value, sizeof(glm::vec4));
			Sizes[p_slot] = 4;
		}

		void Set(uint8_t p_slot, const glm::mat4& p_value)
		{
			std::memcpy(Data[p_slot], &p_value, sizeof(glm::mat4));
			Sizes[p_slot] = 16;
		}

		float GetFloat(uint8_t p_slot) const { return Data[p_slot][0]; }
		int GetInt(uint8_t p_slot) const { return static_cast<int>(Data[p_slot][0]); }

		glm::vec2 GetVec2(uint8_t p_slot) const
		{
			glm::vec2 value;
			std::memcpy(&value, Data[p_slot], sizeof(glm::vec2));

			return value;
		}

		glm::vec3 GetVec3(uint8_t p_slot) const
		{
			glm::vec3 value;
			std::memcpy(&value, Data[p_slot], sizeof(glm::vec3));

			return value;
		}

		glm::vec4 GetVec4(uint8_t p_slot) const
		{
			glm::vec4 value;
			std::memcpy(&value, Data[p_slot], sizeof(glm::vec4));

			return value;
		}

		glm::mat4 GetMat4(uint8_t p_slot) const
		{
			glm::mat4 value;
			std::memcpy(&value, Data[p_slot], sizeof(glm::mat4));

			return value;
		}
	};
}
