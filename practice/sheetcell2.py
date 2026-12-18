from typing import Dict, List, Set

class Sheet:
    def __init__(self):
        self.values: Dict[str, int] = {}
        self.sums: Dict[str, List[str]] = {}  # A=B+C -> {'A': ['B', 'C']}
        self.inverse: Dict[str, Set[str]] = {}  # B->{A}, C->{A}
        self.cache: Dict[str, int] = {}

    def has_loops(self, orig: str, dependents: List[str]) -> bool:
        for dep in dependents:
            if dep == orig:
                return True
            if dep in self.sums and self.has_loops(orig, self.sums[dep]):
                return True
        return False

    def invalidate_cache(self, cell: str) -> None:
        if cell in self.cache:
            del self.cache[cell]
        if cell in self.inverse:
            for inv in self.inverse[cell]:
                self.invalidate_cache(inv)

    def set_cell(self, cell: str, value: str) -> bool:
        # Handle formula
        if value.startswith('='):
            # Python's split is 1 line, handles edge cases perfectly
            parts: List[str] = value[1:].split('+')
            
            if self.has_loops(cell, parts):
                return False

            self.invalidate_cache(cell)
            
            # Clean up old dependencies
            if cell in self.sums:
                for old_dep in self.sums[cell]:
                    if old_dep in self.inverse:
                        self.inverse[old_dep].discard(cell)

            self.sums[cell] = parts
            
            # Add new dependencies
            for dep in parts:
                if dep not in self.inverse:
                    self.inverse[dep] = set()
                self.inverse[dep].add(cell)

            if cell in self.values:
                del self.values[cell]
            return True

        # Handle integer value
        try:
            val: int = int(value)
            self.values[cell] = val
            self.invalidate_cache(cell)
            
            if cell in self.sums:
                for old_dep in self.sums[cell]:
                    if old_dep in self.inverse:
                        self.inverse[old_dep].discard(cell)
                del self.sums[cell]
            return True
        except ValueError:
            print(f"bad value {value}")
            return False

    def get_cell(self, cell: str) -> int:
        if cell in self.cache:
            return self.cache[cell]
        
        if cell in self.values:
            return self.values[cell]
            
        if cell not in self.sums:
            raise RuntimeError(f"getCell: find non existing cell {cell}")
            
        res: int = 0
        for dep in self.sums[cell]:
            res += self.get_cell(dep)
            
        self.cache[cell] = res
        return res

# Tests
def main():
    # Test 1: Exception
    s = Sheet()
    try:
        s.get_cell("A1")
        assert False, "Should have thrown"
    except RuntimeError:
        pass

    # Test 2: Basic logic
    s = Sheet()
    s.set_cell("A1", "123")
    assert s.get_cell("A1") == 123
    s.set_cell("A1", "456")
    assert s.get_cell("A1") == 456
    s.set_cell("A2", "1")
    s.set_cell("B1", "2")
    s.set_cell("B2", "=A1+A2+B1")
    assert s.get_cell("B2") == 459
    print("pass basic tests")

    # Test 3: Multiple hops
    s = Sheet()
    s.set_cell("A", "=B+C")
    s.set_cell("B", "=D+C")
    s.set_cell("C", "3")
    s.set_cell("D", "-7")
    assert s.get_cell("A") == -1
    assert s.get_cell("B") == -4
    
    s.set_cell("B", "=C")
    assert s.get_cell("A") == 6
    assert s.get_cell("B") == 3
    
    s.set_cell("C", "-1")
    assert s.get_cell("A") == -2
    assert s.get_cell("B") == -1
    print("pass multiple hop")

    # Test 4: Loops
    s = Sheet()
    assert s.set_cell("A1", "=A2+A3") == True
    assert s.set_cell("A2", "=A1+A3") == False
    print("pass loop detection")

if __name__ == "__main__":
    main()
