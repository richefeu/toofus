// STATUS: [ ] STABLE  [ ] EXPERIMENTAL  [x] DRAFT

#ifndef FUNCTION_DISPATCHER
#define FUNCTION_DISPATCHER

#include <unordered_map>
#include <functional>
#include <utility>
#include <stdexcept>

template <typename Key, typename R, typename... Args>
class FunctionDispatcher {
public:
    using FunctionType = std::function<R(Args...)>;

    void register_function(const Key& key, FunctionType func) {
        functions_[key] = func;
    }

    R call(const Key& key, Args... args) {
        auto it = functions_.find(key);
        if (it == functions_.end()) {
            throw std::runtime_error("Function not found for key");
        }
        return it->second(args...);
    }

private:
    std::unordered_map<Key, FunctionType> functions_;
};

#endif // FUNCTION_DISPATCHER



// ====== TEST =======
#if 0

//#include "function_dispatcher.hpp"
#include <iostream>
#include <string>

int sub(int a, int b) {return a-b;}

int main() {
    // Dispatcher for functions: int(int, int)
    FunctionDispatcher<std::string, int, int, int> dispatcher;

    // Register functions
    dispatcher.register_function("add", [](int a, int b) { return a + b; });
    dispatcher.register_function("mul", [](int a, int b) { return a * b; });
    dispatcher.register_function("sub", sub);

    std::cout << "Sum: " << dispatcher.call("add", 2, 3) << "\n";
    std::cout << "Product: " << dispatcher.call("mul", 2, 3) << "\n";
    std::cout << "Sub: " << dispatcher.call("sub", 10, 3) << "\n";

    return 0;
}



#endif


