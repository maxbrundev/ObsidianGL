#pragma once

#include <atomic>
#include <condition_variable>
#include <cstdint>
#include <functional>
#include <mutex>
#include <thread>
#include <vector>

namespace ObsidianGL::Threading
{
	class ThreadPool
	{
	public:
		std::vector<std::thread> Workers;

		std::mutex Mutex;
		std::condition_variable ConditionWork;
		std::condition_variable ConditionDone;

		std::function<void(uint32_t)> TaskFunc;
		uint32_t TaskCount = 0;
		std::atomic<uint32_t> NextTask{ 0 };
		std::atomic<uint32_t> CompletedTasks{ 0 };
		uint64_t Generation = 0;

		bool ShutdownFlag = false;

		ThreadPool() = default;

		~ThreadPool()
		{
			Destroy();
		}

		ThreadPool(const ThreadPool&) = delete;
		ThreadPool& operator=(const ThreadPool&) = delete;

		void Initialize(uint32_t p_threadCount)
		{
			ShutdownFlag = false;
			Generation = 0;

			Workers.reserve(p_threadCount);

			for (uint32_t i = 0; i < p_threadCount; ++i)
			{
				Workers.emplace_back([this]()
					{
						WorkerLoop();
					});
			}
		}

		void Destroy()
		{
			{
				std::lock_guard<std::mutex> lock(Mutex);
				ShutdownFlag = true;
			}

			ConditionWork.notify_all();

			for (auto& worker : Workers)
			{
				if (worker.joinable())
				{
					worker.join();
				}
			}

			Workers.clear();
		}

		void ParallelFor(uint32_t p_taskCount, const std::function<void(uint32_t)>& p_func)
		{
			if (p_taskCount == 0)
				return;

			{
				std::lock_guard<std::mutex> lock(Mutex);
				TaskFunc = p_func;
				TaskCount = p_taskCount;
				NextTask.store(0, std::memory_order_release);
				CompletedTasks.store(0, std::memory_order_release);
				++Generation;
			}

			ConditionWork.notify_all();

			DrainTasks();

			std::unique_lock<std::mutex> lock(Mutex);

			ConditionDone.wait(lock, [this]()
				{
					return CompletedTasks.load(std::memory_order_acquire) >= TaskCount;
				});

			TaskCount = 0;
		}

		uint32_t GetThreadCount() const
		{
			return static_cast<uint32_t>(Workers.size());
		}

	private:
		void DrainTasks()
		{
			while (true)
			{
				uint32_t index = NextTask.fetch_add(1, std::memory_order_acq_rel);

				if (index >= TaskCount)
					break;

				TaskFunc(index);

				uint32_t completed = CompletedTasks.fetch_add(1, std::memory_order_acq_rel) + 1;

				if (completed >= TaskCount)
				{
					std::lock_guard<std::mutex> lock(Mutex);
					ConditionDone.notify_one();
				}
			}
		}

		void WorkerLoop()
		{
			uint64_t lastGeneration = 0;

			while (true)
			{
				{
					std::unique_lock<std::mutex> lock(Mutex);
					ConditionWork.wait(lock, [this, &lastGeneration]()
						{
							return ShutdownFlag || Generation > lastGeneration;
						});

					if (ShutdownFlag)
						return;

					lastGeneration = Generation;
				}

				DrainTasks();
			}
		}
	};
}