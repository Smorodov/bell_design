#include "../src/core/config_schema.hpp"
#include <iostream>
#include <stdexcept>

static void require(bool condition, const char* message) {
    if (!condition) throw std::runtime_error(message);
}

int main() {
    try {
        const auto valid = bell::json::Parser(R"({"schema_version":1,"payload":{}})").parse();
        require(bell::config::require_schema_version(valid, 1, "test config") == 1,
                "supported schema version must be returned");

        for (const char* invalid : {
            R"({"payload":{}})",
            R"({"schema_version":0})",
            R"({"schema_version":1.5})",
            R"({"schema_version":"1"})",
            R"({"schema_version":2})",
            R"([])"
        }) {
            bool rejected = false;
            try {
                const auto value = bell::json::Parser(invalid).parse();
                (void)bell::config::require_schema_version(value, 1, "test config");
            } catch (const std::exception&) { rejected = true; }
            require(rejected, "invalid or incompatible schema must be rejected");
        }
        std::cout << "Shared configuration schema contract passed\n";
        return 0;
    } catch (const std::exception& e) {
        std::cerr << e.what() << '\n';
        return 1;
    }
}
