# Makefile for MetaSAIGE C++ implementation
# This is a convenience wrapper around CMake

BUILD_DIR = build
TARGET = metasaige

.PHONY: all clean install test setup

all: setup
	cd $(BUILD_DIR) && make -j$(shell nproc)

setup:
	mkdir -p $(BUILD_DIR)
	cd $(BUILD_DIR) && cmake ..

clean:
	rm -rf $(BUILD_DIR)
	mkdir -p $(BUILD_DIR)

install: all
	cd $(BUILD_DIR) && make install

test: all
	cd $(BUILD_DIR) && ./test_metasaige

debug:
	mkdir -p $(BUILD_DIR)
	cd $(BUILD_DIR) && cmake -DCMAKE_BUILD_TYPE=Debug .. && make -j$(shell nproc)

release:
	mkdir -p $(BUILD_DIR)
	cd $(BUILD_DIR) && cmake -DCMAKE_BUILD_TYPE=Release .. && make -j$(shell nproc)

run: all
	cd $(BUILD_DIR) && ./$(TARGET)

help:
	@echo "Available targets:"
	@echo "  all      - Build the project (default)"
	@echo "  clean    - Clean build directory"
	@echo "  install  - Install the executable"
	@echo "  test     - Run tests"
	@echo "  debug    - Build debug version"
	@echo "  release  - Build release version"
	@echo "  run      - Build and run the executable"
	@echo "  help     - Show this help message"