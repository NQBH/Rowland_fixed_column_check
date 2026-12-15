# Build and run the C++26 ports of the verification programs.
#   make                    build the four programs
#   make check              build, then run all four (nonzero exit on any failure)
#   make CXX=clang++        use another compiler (needs C++26 and <print>)
#   make CXXFLAGS='-std=c++26 -O3'   portable build without -march=native
# Requirements: GCC 14+ or Clang 18+ with libstdc++ 14+, and GMP with its C++
# interface (Debian/Ubuntu: libgmp-dev; macOS: brew install gmp).

CXX      ?= g++
CXXFLAGS ?= -std=c++26 -O3 -march=native -Wall -Wextra
LDLIBS   ?= -lgmpxx -lgmp
PROGRAMS := verify_rowland verify_sec3 verify_local verify_extrema

all: $(PROGRAMS)

%: %.cpp common.hpp
	$(CXX) $(CXXFLAGS) $(CPPFLAGS) $(LDFLAGS) -o $@ $< $(LDLIBS)

check: all
	@for p in $(PROGRAMS); do ./$$p || exit 1; done

clean:
	rm -f $(PROGRAMS)

.PHONY: all check clean
