#pragma once

#include <string>

namespace OnyxTools::Utils
{
	class PathParser
	{
	public:
		enum class EFileType
		{
			UNKNOWN,
			MODEL,
			TEXTURE,
			SHADER,
			FONT
		};

		PathParser() = delete;

		static std::string MakeWindowsStyle(const std::string& p_path);
		static std::string MakeNonWindowsStyle(const std::string& p_path);

		static std::string GetFriendlyPath(const std::string& p_path);
		static std::string GetContainingFolder(const std::string& p_path);
		static std::string GetElementName(const std::string& p_path);
		static std::string GetExtension(const std::string& p_path);

		static std::string FileTypeToString(EFileType p_fileType);
		static EFileType StringToFileType(const std::string& p_type);
		static EFileType GetFileType(const std::string& p_path);
	};
}
