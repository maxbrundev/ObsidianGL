#pragma once

#include <filesystem>

#include <OnyxTools/Utils/PathParser.h>

namespace OnyxCore::Managers
{
	template<typename T>
	T* AResourceManager<T>::LoadResource(const std::string& p_path)
	{
		const std::string realPath = GetRealPath(p_path);

		if (auto it = m_resources.find(p_path); it != m_resources.end())
			return it->second;

		T* resource = CreateResource(realPath);

		if (resource)
		{
			m_resources[p_path] = resource;
		}

		return resource;
	}

	template<typename T>
	void AResourceManager<T>::UnloadResource(const std::string& p_path)
	{
		if (auto it = m_resources.find(p_path); it != m_resources.end())
		{
			DestroyResource(it->second);
			m_resources.erase(it);
		}
	}

	template<typename T>
	bool AResourceManager<T>::MoveResource(const std::string& p_previousPath, const std::string& p_newPath)
	{
		if (auto it = m_resources.find(p_previousPath); it != m_resources.end())
		{
			T* resource = it->second;
			m_resources.erase(it);
			m_resources[p_newPath] = resource;

			return true;
		}

		return false;
	}

	template<typename T>
	void AResourceManager<T>::ReloadResource(const std::string& p_path)
	{
		if (auto it = m_resources.find(p_path); it != m_resources.end())
		{
			ReloadResource(it->second, GetRealPath(p_path));
		}
	}

	template<typename T>
	bool AResourceManager<T>::IsResourceRegistered(const std::string& p_path) const
	{
		return m_resources.contains(p_path);
	}

	template<typename T>
	void AResourceManager<T>::UnloadResources()
	{
		for (auto& [path, resource] : m_resources)
		{
			DestroyResource(resource);
		}
		m_resources.clear();
	}

	template<typename T>
	T* AResourceManager<T>::RegisterResource(const std::string& p_path, T* p_instance)
	{
		m_resources[p_path] = p_instance;

		return p_instance;
	}

	template<typename T>
	void AResourceManager<T>::UnregisterResource(const std::string& p_path)
	{
		m_resources.erase(p_path);
	}

	template<typename T>
	T* AResourceManager<T>::GetResource(const std::string& p_path, bool p_tryToLoadIfNotFound)
	{
		if (auto it = m_resources.find(p_path); it != m_resources.end())
			return it->second;

		if (p_tryToLoadIfNotFound)
			return LoadResource(p_path);

		return nullptr;
	}

	template<typename T>
	T* AResourceManager<T>::operator[](const std::string& p_path)
	{
		return GetResource(p_path);
	}

	template<typename T>
	void AResourceManager<T>::ProvideAssetPaths(const std::string& p_projectAssetsPath, const std::string& p_engineAssetsPath)
	{
		PROJECT_ASSETS_PATH = p_projectAssetsPath;
		ENGINE_ASSETS_PATH = p_engineAssetsPath;
	}

	template<typename T>
	std::string AResourceManager<T>::GetRealPath(const std::string& p_path) const
	{
		if (p_path.empty()) return p_path;

		const std::string normalizedPath = OnyxTools::Utils::PathParser::MakeNonWindowsStyle(p_path);

		if (std::filesystem::path(normalizedPath).is_absolute())
			return std::filesystem::path(normalizedPath).lexically_normal().generic_string();

		if (normalizedPath[0] == ':')
			return std::filesystem::path(ENGINE_ASSETS_PATH + normalizedPath.substr(1)).lexically_normal().generic_string();

		return std::filesystem::path(PROJECT_ASSETS_PATH + normalizedPath).lexically_normal().generic_string();
	}
}
