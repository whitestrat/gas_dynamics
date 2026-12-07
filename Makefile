# ============================================================
#  Gas dynamics 1D solver — Makefile
# ============================================================
#  Структура:
#    src/lib/            — общие заголовки (header-only)
#    src/modules/<type>/ — модули, собираемые в .so
#    src/tasks/          — исполняемые программы
#
#  Результат сборки:
#    build/tasks/gd1d         — решатель
#    build/tasks/test_riemann — тест Римана
#    build/modules/*.so       — плагины
# ============================================================

CXX      := g++
CXXSTD   := -std=c++20
CXXFLAGS := $(CXXSTD) -O3 -march=native -Wall -Wextra -Isrc
LDFLAGS  := -ldl
RPATH    := -Wl,-rpath,'$$ORIGIN/../modules'

BUILD    := build
TASKS    := $(BUILD)/tasks
MODS     := $(BUILD)/modules

APP      := $(TASKS)/gd1d
TEST_APP := $(TASKS)/test_riemann

# ---- Список модулей: build/target.so : src/source.cpp ------
MODULES := \
    $(MODS)/ideal_gas.so:src/modules/eos/ideal_gas.cpp \
    $(MODS)/exact.so:src/modules/riemann/exact.cpp \
    $(MODS)/godunov.so:src/modules/flows1d/godunov.cpp \
	$(MODS)/godunov_kolgan.so:src/modules/flows1d/godunov_kolgan.cpp \
	$(MODS)/GKR.so:src/modules/flows1d/GKR.cpp \
    $(MODS)/zero_gradient.so:src/modules/bc1d/zero_gradient.cpp \
    $(MODS)/write_csv.so:src/modules/writers/write_csv.cpp

MODULE_TARGETS := $(foreach m,$(MODULES),$(firstword $(subst :, ,$(m))))

# ---- Общие заголовки (от них зависят все) ------------------
HDRS := \
    src/lib/data_struct.hpp \
    src/lib/module_loader.hpp \
    src/modules/eos/eos_intf.hpp \
    src/modules/riemann/riemann_intf.hpp \
    src/modules/flows1d/flows1d_intf.hpp \
    src/modules/bc1d/bc1d_intf.hpp \
    src/modules/writers/writer_intf.hpp

# ============================================================
#  Цели
# ============================================================

.PHONY: all dirs clean run test print-%

all: dirs $(APP) $(MODULE_TARGETS)

dirs:
	@mkdir -p $(TASKS) $(MODS)

# ---- Основная программа ------------------------------------
$(APP): src/tasks/gd1d.cpp $(HDRS) | dirs
	$(CXX) $(CXXFLAGS) -o $@ $< $(LDFLAGS) $(RPATH)

# ---- Тест Римана -------------------------------------------
$(TEST_APP): src/tasks/test_riemann.cpp $(HDRS) | dirs
	$(CXX) $(CXXFLAGS) -o $@ $< $(LDFLAGS) $(RPATH)

# ---- Модули (шаблонное правило) ----------------------------
define MODULE_RULE
$(1): $(2) $(HDRS) | dirs
	$$(CXX) $$(CXXFLAGS) -shared -fPIC -o $$@ $$<
endef

$(foreach m,$(MODULES),$(eval $(call MODULE_RULE,$(firstword $(subst :, ,$(m))),$(lastword $(subst :, ,$(m))))))

# ---- Удобные цели ------------------------------------------
run: all
	./$(APP) ./config.json

test: dirs $(TEST_APP) $(MODULE_TARGETS)
	./$(TEST_APP)

clean:
	rm -rf $(BUILD)

print-%:
	@echo '$*=$($*)'