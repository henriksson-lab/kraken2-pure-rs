/// Expand a spaced seed mask by a given bit expansion factor.
/// Each bit in the original mask is expanded to `factor` bits.
/// E.g., 010110 expanded by factor 2 becomes 001100111100.
///
/// Exact port of C++ `ExpandSpacedSeedMask()` from `utilities.cc`.
pub fn expand_spaced_seed_mask(mask: &mut u64, bit_expansion_factor: i32) {
    let mut new_mask: u64 = 0;
    let bits: u64 = (1u64 << bit_expansion_factor) - 1;

    for i in (0..64 / bit_expansion_factor).rev() {
        new_mask <<= bit_expansion_factor;
        if (*mask >> i) & 1 != 0 {
            new_mask |= bits;
        }
    }
    *mask = new_mask;
}

/// Split a string by a delimiter, up to max_fields pieces.
/// Exact port of C++ `SplitString()` from `utilities.cc`.
pub fn split_string(s: &str, delim: &str, max_fields: usize) -> Vec<String> {
    let mut output = Vec::new();
    let mut pos1 = 0;
    let mut field_ct = 0;

    while field_ct < max_fields {
        field_ct += 1;
        if let Some(pos2) = s[pos1..].find(delim) {
            output.push(s[pos1..pos1 + pos2].to_string());
            pos1 += pos2 + delim.len();
        } else {
            output.push(s[pos1..].to_string());
            break;
        }
    }
    output
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_expand_spaced_seed_mask() {
        // 010110 expanded by 2 -> 001100111100
        let mut mask = 0b010110u64;
        expand_spaced_seed_mask(&mut mask, 2);
        assert_eq!(mask, 0b001100111100);

        // All zeros stays zero
        let mut mask = 0u64;
        expand_spaced_seed_mask(&mut mask, 2);
        assert_eq!(mask, 0);

        // All ones: 1111 expanded by 3 -> 111111111111
        let mut mask = 0b1111u64;
        expand_spaced_seed_mask(&mut mask, 3);
        assert_eq!(mask, 0b111111111111);

        // 111000 expanded by 2 -> 110000000000 (wait, let me think)
        // Actually: bit 0=0, bit 1=0, bit 2=0, bit 3=1, bit 4=1, bit 5=1
        // Expansion iterates i from (64/factor - 1) down to 0
        // For factor=2, 64/2=32, i from 31..0
        // For mask=0b111000 (=56), bits 3,4,5 are set
        let mut mask = 0b111000u64;
        expand_spaced_seed_mask(&mut mask, 2);
        assert_eq!(mask, 0b111111000000);
    }

    #[test]
    fn test_split_string() {
        assert_eq!(
            split_string("a\tb\tc", "\t", usize::MAX),
            vec!["a", "b", "c"]
        );
        assert_eq!(split_string("a\tb\tc", "\t", 2), vec!["a", "b"]);
        assert_eq!(split_string("hello", "\t", usize::MAX), vec!["hello"]);
        assert_eq!(
            split_string("a::b::c", "::", usize::MAX),
            vec!["a", "b", "c"]
        );
    }
}

/// Exact port of libstdc++ `std::sort` (introsort + final insertion sort,
/// `_S_threshold = 16`), as used by the C++ reports. `std::sort` is not
/// stable: for more than 16 elements, equal elements end up in an order that
/// differs from a stable sort, which changes report line order for tied
/// siblings. `less` is the C++ comparator (strict weak ordering).
pub(crate) fn cxx_std_sort<T: Copy, F: FnMut(&T, &T) -> bool>(v: &mut [T], mut less: F) {
    const THRESHOLD: usize = 16;
    let n = v.len();
    if n == 0 {
        return;
    }
    let depth_limit = 2 * (usize::BITS - 1 - n.leading_zeros()) as usize;
    introsort_loop(v, 0, n, depth_limit, &mut less);
    // __final_insertion_sort
    if n > THRESHOLD {
        insertion_sort(v, 0, THRESHOLD, &mut less);
        for i in THRESHOLD..n {
            unguarded_linear_insert(v, i, &mut less);
        }
    } else {
        insertion_sort(v, 0, n, &mut less);
    }

    fn introsort_loop<T: Copy, F: FnMut(&T, &T) -> bool>(
        v: &mut [T],
        first: usize,
        mut last: usize,
        mut depth_limit: usize,
        less: &mut F,
    ) {
        while last - first > THRESHOLD {
            if depth_limit == 0 {
                // __partial_sort(first, last, last): make_heap + sort_heap
                heap_sort(&mut v[first..last], less);
                return;
            }
            depth_limit -= 1;
            // __unguarded_partition_pivot
            let mid = first + (last - first) / 2;
            move_median_to_first(v, first, first + 1, mid, last - 1, less);
            let cut = unguarded_partition(v, first + 1, last, first, less);
            introsort_loop(v, cut, last, depth_limit, less);
            last = cut;
        }
    }

    fn move_median_to_first<T: Copy, F: FnMut(&T, &T) -> bool>(
        v: &mut [T],
        result: usize,
        a: usize,
        b: usize,
        c: usize,
        less: &mut F,
    ) {
        if less(&v[a], &v[b]) {
            if less(&v[b], &v[c]) {
                v.swap(result, b);
            } else if less(&v[a], &v[c]) {
                v.swap(result, c);
            } else {
                v.swap(result, a);
            }
        } else if less(&v[a], &v[c]) {
            v.swap(result, a);
        } else if less(&v[b], &v[c]) {
            v.swap(result, c);
        } else {
            v.swap(result, b);
        }
    }

    fn unguarded_partition<T: Copy, F: FnMut(&T, &T) -> bool>(
        v: &mut [T],
        mut first: usize,
        mut last: usize,
        pivot: usize,
        less: &mut F,
    ) -> usize {
        loop {
            while less(&v[first], &v[pivot]) {
                first += 1;
            }
            last -= 1;
            while less(&v[pivot], &v[last]) {
                last -= 1;
            }
            if first >= last {
                return first;
            }
            v.swap(first, last);
            first += 1;
        }
    }

    fn insertion_sort<T: Copy, F: FnMut(&T, &T) -> bool>(
        v: &mut [T],
        first: usize,
        last: usize,
        less: &mut F,
    ) {
        if first == last {
            return;
        }
        for i in first + 1..last {
            if less(&v[i], &v[first]) {
                let val = v[i];
                v.copy_within(first..i, first + 1);
                v[first] = val;
            } else {
                unguarded_linear_insert(v, i, less);
            }
        }
    }

    fn unguarded_linear_insert<T: Copy, F: FnMut(&T, &T) -> bool>(
        v: &mut [T],
        mut last: usize,
        less: &mut F,
    ) {
        let val = v[last];
        let mut next = last - 1;
        while less(&val, &v[next]) {
            v[last] = v[next];
            last = next;
            next -= 1;
        }
        v[last] = val;
    }

    fn heap_sort<T: Copy, F: FnMut(&T, &T) -> bool>(v: &mut [T], less: &mut F) {
        let len = v.len();
        // make_heap
        if len >= 2 {
            let mut parent = (len - 2) / 2;
            loop {
                let value = v[parent];
                adjust_heap(v, parent, len, value, less);
                if parent == 0 {
                    break;
                }
                parent -= 1;
            }
        }
        // sort_heap
        let mut last = len;
        while last > 1 {
            last -= 1;
            // __pop_heap(first, last, last)
            let value = v[last];
            v[last] = v[0];
            adjust_heap(v, 0, last, value, less);
        }
    }

    fn adjust_heap<T: Copy, F: FnMut(&T, &T) -> bool>(
        v: &mut [T],
        mut hole: usize,
        len: usize,
        value: T,
        less: &mut F,
    ) {
        let top = hole;
        let mut second = hole;
        while second < (len - 1) / 2 {
            second = 2 * (second + 1);
            if less(&v[second], &v[second - 1]) {
                second -= 1;
            }
            v[hole] = v[second];
            hole = second;
        }
        if len & 1 == 0 && second == (len - 2) / 2 {
            second = 2 * (second + 1);
            v[hole] = v[second - 1];
            hole = second - 1;
        }
        // __push_heap
        let mut parent = if hole > 0 { (hole - 1) / 2 } else { 0 };
        while hole > top && less(&v[parent], &value) {
            v[hole] = v[parent];
            hole = parent;
            parent = if hole > 0 { (hole - 1) / 2 } else { 0 };
        }
        v[hole] = value;
    }
}
