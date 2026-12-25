//! The order in which Java's `HashMap<Long, ...>` lists its entries when nothing was ever removed. The numbers of mesh nodes collide
//! so often that buckets become red-black trees, whose root Java moves to the front of the bucket.

const NONE: usize = usize::MAX;

/// Entry of a bucket: `next` is the order of the listing, the others are the tree.
#[derive(Clone, Copy)]
struct Entry { hash: u32, key: i64, next: usize, parent: usize, left: usize, right: usize, red: bool }

struct Map { entries: Vec<Entry>, /// First entry of each bucket, and whether it is a tree.
    buckets: Vec<(usize, bool)> }

/// Numbers of the keys, all different, in the order of the listing.
pub(super) fn order(keys: impl Iterator<Item = i64>) -> Vec<usize> {
    let mut map = Map { entries: Vec::new(), buckets: vec![(NONE, false); 16] };
    for key in keys { map.insert(key); }
    map.buckets.iter().flat_map(|b| map.listed(b.0)).collect()
}

impl Map {
    fn listed(&self, first: usize) -> impl Iterator<Item = usize> + '_ {
        std::iter::successors((first != NONE).then_some(first), |&i| Some(self.entries[i].next).filter(|&n| n != NONE))
    }

    fn insert(&mut self, key: i64) {
        let hash = (key ^ (key as u64 >> 32) as i64) as u32;
        let hash = hash ^ hash >> 16;
        let x = self.entries.len();
        self.entries.push(Entry { hash, key, next: NONE, parent: NONE, left: NONE, right: NONE, red: false });
        let b = hash as usize & (self.buckets.len() - 1);
        let (first, tree) = self.buckets[b];
        if first == NONE { self.buckets[b].0 = x; } else if tree {
            let root = self.root(first);
            let parent = self.descend(root, x);
            (self.entries[x].next, self.entries[parent].next) = (self.entries[parent].next, x);
            let root = self.hang(root, parent, x);
            self.lead_with(b, root);
        } else {
            let (count, last) = self.listed(first).fold((0, first), |(n, _), i| (n + 1, i));
            self.entries[last].next = x;
            if count >= 8 { if self.buckets.len() < 64 { self.resize(); } else { self.make_tree(b); } }
        }
        if self.entries.len() > self.buckets.len() / 4 * 3 { self.resize(); }
    }

    fn resize(&mut self) {
        let n = self.buckets.len();
        self.buckets.resize(2 * n, (NONE, false));
        for b in 0..n {
            let (first, tree) = self.buckets[b];
            let (high, low): (Vec<usize>, Vec<usize>) = self.listed(first).partition(|&i| self.entries[i].hash as usize & n != 0);
            for (part, other, b) in [(&low, &high, b), (&high, &low, b + n)] {
                for (k, &i) in part.iter().enumerate() { self.entries[i].next = part.get(k + 1).copied().unwrap_or(NONE); }
                let tree = tree && part.len() > 6;
                self.buckets[b] = (part.first().copied().unwrap_or(NONE), tree);
                // a bucket that was not divided keeps its tree
                if tree && !other.is_empty() { self.make_tree(b); }
            }
        }
    }

    fn make_tree(&mut self, b: usize) {
        let members: Vec<usize> = self.listed(self.buckets[b].0).collect();
        let mut root = members[0];
        for (k, &x) in members.iter().enumerate() {
            Entry { parent: self.entries[x].parent, left: self.entries[x].left, right: self.entries[x].right, red: self.entries[x].red, .. } = Entry { parent: NONE, left: NONE, right: NONE, red: false, ..self.entries[x] };
            if k > 0 { let parent = self.descend(root, x); root = self.hang(root, parent, x); }
        }
        self.buckets[b].1 = true;
        self.lead_with(b, root);
    }

    fn root(&self, mut i: usize) -> usize { while self.entries[i].parent != NONE { i = self.entries[i].parent; } i }

    fn before(&self, x: usize, p: usize) -> bool {
        let signed = |i: usize| (self.entries[i].hash as i32, self.entries[i].key);
        signed(x) < signed(p)
    }

    /// The entry below which a new one belongs.
    fn descend(&self, root: usize, x: usize) -> usize {
        let mut p = root;
        loop {
            let next = if self.before(x, p) { self.entries[p].left } else { self.entries[p].right };
            if next == NONE { return p; }
            p = next;
        }
    }

    /// Hangs an entry below another one and restores the balance; gives the new root.
    fn hang(&mut self, mut root: usize, parent: usize, mut x: usize) -> usize {
        self.entries[x].parent = parent;
        if self.before(x, parent) { self.entries[parent].left = x; } else { self.entries[parent].right = x; }
        self.entries[x].red = true;
        loop {
            let p = self.entries[x].parent;
            if p == NONE { self.entries[x].red = false; return x; }
            let g = self.entries[p].parent;
            if !self.entries[p].red || g == NONE { return root; }
            let left = p == self.entries[g].left;
            let uncle = if left { self.entries[g].right } else { self.entries[g].left };
            if uncle != NONE && self.entries[uncle].red {
                (self.entries[uncle].red, self.entries[p].red, self.entries[g].red) = (false, false, true);
                x = g;
                continue;
            }
            let inner = if left { self.entries[p].right } else { self.entries[p].left };
            if x == inner { x = p; root = self.rotate(root, p, left); }
            let p = self.entries[x].parent;
            self.entries[p].red = false;
            let g = self.entries[p].parent;
            if g != NONE { self.entries[g].red = true; root = self.rotate(root, g, !left); }
        }
    }

    /// Turns the tree at an entry, which goes down on the `left`; gives the new root.
    fn rotate(&mut self, root: usize, p: usize, left: bool) -> usize {
        let e = self.entries[p];
        let r = if left { e.right } else { e.left };
        let inner = if left { self.entries[r].left } else { self.entries[r].right };
        *(if left { &mut self.entries[p].right } else { &mut self.entries[p].left }) = inner;
        if inner != NONE { self.entries[inner].parent = p; }
        *(if left { &mut self.entries[r].left } else { &mut self.entries[r].right }) = p;
        (self.entries[r].parent, self.entries[p].parent) = (e.parent, r);
        if e.parent == NONE { self.entries[r].red = false; return r; }
        let above = &mut self.entries[e.parent];
        *(if above.left == p { &mut above.left } else { &mut above.right }) = r;
        root
    }

    fn lead_with(&mut self, b: usize, root: usize) {
        let first = self.buckets[b].0;
        if root == first { return; }
        let before = self.listed(first).find(|&i| self.entries[i].next == root);
        if let Some(i) = before { self.entries[i].next = self.entries[root].next; }
        self.entries[root].next = first;
        self.buckets[b].0 = root;
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Nodes in rings around the first one: their number and a hash of the order that Java gives.
    #[test]
    fn order_is_that_of_java() {
        for (along, across, count, expected) in [(3, 3, 49, -7023908014048045854), (12, 9, 475, -4485601753049059587), (60, 40, 9801, 8451524475412693872), (5, 300, 6611, -4644760679326052385), (300, 5, 6611, 7217035965568544709)] {
            let ring = |k: i64| (-k..=k).flat_map(move |i| (-k..=k).map(move |j| (i, j))).filter(move |&(i, j)| i.abs().max(j.abs()) == k && i.abs() <= along && j.abs() <= across);
            let order = order((0..=along.max(across)).flat_map(ring).map(|(i, j)| i << 32 | j & 0xffff));
            assert_eq!(order.len(), count);
            assert_eq!(order.iter().fold(0i64, |h, &v| h.wrapping_mul(31).wrapping_add(v as i64)), expected);
        }
    }

    /// The same after every single key, for keys that collide often: two numbers of a generator, the second one times a power of two.
    #[test]
    fn order_is_that_of_java_after_every_key() {
        for ([along, across, unit], count, expected) in [([32, 64, 64], 1042, -489897938012344869), ([256, 8, 1024], 1078, -2067430022358757881), ([8, 256, 16], 1060, 2251480279181982874), ([1000, 1, 1], 778, -8511252920823361743)] {
            let (mut x, mut keys) = (1u64, Vec::new());
            for _ in 0..1500 {
                x = x.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
                let i = (x >> 33) as i64 % along;
                let key = i << 32 | (i ^ ((x >> 45) as i64 % across * unit)) & 0xffff;
                if !keys.contains(&key) { keys.push(key); }
            }
            assert_eq!(keys.len(), count);
            let found = (1..=count).fold(0i64, |all, n| {
                let order = order(keys[..n].iter().copied());
                all.wrapping_mul(31).wrapping_add(order.iter().fold(0i64, |h, &v| h.wrapping_mul(31).wrapping_add(v as i64)))
            });
            assert_eq!(found, expected);
        }
    }
}
