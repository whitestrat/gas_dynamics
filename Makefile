CXX      := g++
CXXFLAGS := -std=c++20 -O2 -Wall -Wextra -Isrc
LDFLAGS  := -ldl
RPATH    := -Wl,-rpath,'$$ORIGIN/../modules'

BUILD   := build
APP     := $(BUILD)/tasks/test_riemann
EOS_SO  := $(BUILD)/modules/ideal_gas.so
RMN_SO  := $(BUILD)/modules/riemann_exact.so

# Общие заголовки, от которых зависят модули
HDRS := \
    src/lib/data_struct.hpp \
    src/modules/eos/eos_intf.hpp \
    src/modules/riemann/riemann_intf.hpp

.PHONY: all run clean dirs

all: $(APP) $(EOS_SO) $(RMN_SO)

# --- EOS (ideal_gas) ---
$(EOS_SO): src/modules/eos/ideal_gas.cpp $(HDRS) | dirs
	$(CXX) $(CXXFLAGS) -shared -fPIC -o $@ $<

# --- Riemann solver (exact) ---
$(RMN_SO): src/modules/riemann/exact.cpp $(HDRS) | dirs
	$(CXX) $(CXXFLAGS) -shared -fPIC -o $@ $<

# --- Тестовая программа ---
$(APP): src/tasks/test_riemann.cpp src/lib/module_loader.hpp $(HDRS) | dirs
	$(CXX) $(CXXFLAGS) -o $@ $< $(LDFLAGS) $(RPATH)

dirs:
	@mkdir -p $(BUILD)/tasks $(BUILD)/modules

run: all
	./$(APP)

clean:
	rm -rf $(BUILD)