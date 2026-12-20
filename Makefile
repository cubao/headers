PROJECT_SOURCE_DIR ?= $(abspath ./)
PROJECT_NAME ?= $(shell basename $(PROJECT_SOURCE_DIR))
NUM_JOBS ?= 8

all:
	@echo nothing special

clean:
	rm -rf build dist cubao_headers site wheelhouse *.egg-info
force_clean:
	docker run --rm -v `pwd`:`pwd` -w `pwd` -it alpine/make make clean
.PHONY: clean force_clean

test:
	mkdir -p build
	$(CXX) $(CXXFLAGS) -std=c++17 -UNDEBUG -Iinclude tests/test_packedrtree.cpp -o build/test_packedrtree
	build/test_packedrtree
.PHONY: test

package:
	mkdir -p cubao_headers
	cp -rf include cubao_headers
	python3 generate_setup.py > setup.py
	python3 setup.py sdist

upload:
	python3 -m pip install twine
	twine upload dist/cubao_headers-*.tar.gz -r pypi
