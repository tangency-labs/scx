// Written for solidcorex (issue #430).
//! Files the caller has already read, joined into one assembly.
//!
//! The caller reads the main file, looks at what its parts name ([`Part::external_files`]), decides
//! what to open, reads that, and so on; then [`join`] puts the product trees together: where a
//! part has no body in its own file and names a file that was read, that file's product is the
//! part, and stands wherever the part is used. Nothing here opens a file or reads geometry, and
//! nothing of the trees is copied: a [`Joined`] points into them.
//!
//! What is joined:
//!
//! - **One product of the file.** The file's top-level product is the part. Of several, the only
//!   one with the part's part number, else the only one with its name; else every one of them is
//!   placed as a component of the part ([`JoinWarning::SeveralProducts`]). Top-level products that
//!   hold nothing (a managed document's own) do not count beside others.
//! - **The file's frame is the part's.** Both are in millimetres by the time they are read.
//! - **A part with bodies of its own keeps them**, and the file is not joined
//!   ([`JoinWarning::OwnBodies`]): the bodies would otherwise stand there twice. A part with
//!   components of its own takes only the bodies of the file's product, not its components, for
//!   the same reason.
//! - **Of several files of one part that were read, one**: the first that says it is the part's
//!   shape ([`ExternalFile::defines_shape`]), else the first ([`JoinWarning::NotTheShape`] where
//!   another is said to be). Each other one with the same claim is said
//!   ([`JoinWarning::AlsoRead`]).
//!
//! What is joined are the bodies in [`ProductTree::placed`]. The construction geometry, the
//! alternative shapes and the meshes of a file stay in its own tree.
//!
//! What cannot be joined is left out and said, never the whole assembly: a file that was not
//! read, files that name each other, more files inside files, or more levels of components across
//! all of them, than [`MAX_ASSEMBLY_DEPTH`], and
//! what passes the limits a single file's tree has ([`MAX_VISITS`], [`MAX_PLACED`]).

use std::collections::{BTreeMap, BTreeSet};
use std::rc::Rc;

use scx_num::math::Affine;
use scx_p21::product::{MAX_ASSEMBLY_DEPTH, MAX_VISITS};

use super::ExternalFile;
use crate::products::{MAX_PLACED, Part, ProductTree, Unplaced, World, composed};

/// A file the caller has read.
#[derive(Clone, Copy, Debug)]
pub struct ReadFile<'a> {
    /// Its name, with its folder below the main file's: `bolt.stp`, `parts/bolt.stp`.
    pub name: &'a str,
    /// Its product tree ([`Imported::products`](crate::Imported::products)).
    pub products: &'a ProductTree,
}

/// Something of one of the files: the file (index into the list joined) and the index in it.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
pub struct In {
    /// The file.
    pub file: usize,
    /// The index of the instance, part or body in the file's [`ProductTree`].
    pub index: usize,
}

/// Where something sits in the main file's world frame.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Place {
    /// The map from its own frame to the world, in millimetres ([`World::Placed`]).
    Placed(Affine),
    /// Not known, and why ([`World::Unplaced`]).
    Unplaced {
        /// The file whose entities the cause names.
        file: usize,
        /// The cause.
        why: Unplaced,
    },
}

impl Place {
    /// The placement, when there is one.
    #[must_use]
    pub const fn placed(&self) -> Option<&Affine> {
        match self {
            Self::Placed(a) => Some(a),
            Self::Unplaced { .. } => None,
        }
    }
}

/// One use of a part in the joined assembly.
#[derive(Clone, Debug, PartialEq)]
pub struct JoinedInstance {
    /// The instance, in the file that uses the part.
    pub instance: In,
    /// The top-level instances that define it, each in the file the one before names: empty
    /// where nothing was joined to it.
    pub defined_by: Vec<In>,
    /// The instance it is used in (index into [`Joined::instances`], lower than its own);
    /// `None` for a top-level one.
    pub parent: Option<usize>,
    /// Where it is.
    pub place: Place,
}

/// One body of the joined assembly.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct JoinedBody {
    /// The body: its file and its index in that file's [`ProductTree::placed`].
    pub body: In,
    /// The instance it is part of (index into [`Joined::instances`]).
    pub instance: usize,
    /// Where it is.
    pub place: Place,
}

/// What was not joined, or not as plainly as the files would have it. Each is said once,
/// however often the part is used.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
#[non_exhaustive]
pub enum JoinWarning {
    /// None of the files the part names was read: it is in the assembly with no body.
    Missing {
        /// The part, whose [`Part::external_files`] names them.
        part: In,
    },
    /// The file is joined to the part as its shape, but the part says that another, which was not
    /// read, is: this one may be only about the part.
    NotTheShape {
        /// The part.
        part: In,
        /// The file joined.
        file: usize,
    },
    /// The part names this file too, with no less claim to be its shape than the one taken. Only
    /// one file is taken for a part, so this one is not joined to it.
    AlsoRead {
        /// The part.
        part: In,
        /// The file not joined.
        file: usize,
    },
    /// The part has bodies in its own file, so the file it names is not joined to it.
    OwnBodies {
        /// The part.
        part: In,
        /// The file not joined.
        file: usize,
    },
    /// The part has components in its own file, so those of the file it names are left out.
    ComponentsLeftOut {
        /// The part.
        part: In,
        /// The file.
        file: usize,
    },
    /// The part's name for the file is one of a loop of files that name each other, each of
    /// which is said. The one that would open a file a second time is not followed.
    Loop {
        /// The part that names it.
        part: In,
        /// The file.
        file: usize,
    },
    /// The file is more than [`MAX_ASSEMBLY_DEPTH`] files down, and is not joined.
    TooDeep {
        /// The part that names it.
        part: In,
        /// The file.
        file: usize,
    },
    /// The part would stand more than [`MAX_ASSEMBLY_DEPTH`] levels below the top, counted
    /// across the files: it and what is below it are left out there, as in one file.
    ComponentTooDeep {
        /// The part.
        part: In,
    },
    /// The file has no product.
    NoProduct {
        /// The part that names it.
        part: In,
        /// The file.
        file: usize,
    },
    /// The file has several top-level products and none, or more than one, is known by the
    /// part's number or name: all are components of the part.
    SeveralProducts {
        /// The part that names it.
        part: In,
        /// The file.
        file: usize,
    },
    /// The assembly has [`MAX_VISITS`] instances; the rest are left out.
    InstancesLeftOut,
    /// The assembly has [`MAX_PLACED`] bodies; the rest are left out.
    BodiesLeftOut,
}

/// Several files as one assembly.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct Joined {
    /// The expanded tree, each instance after the one it is used in.
    pub instances: Vec<JoinedInstance>,
    /// Every body of every instance.
    pub bodies: Vec<JoinedBody>,
    /// What was left out, in the order met.
    pub warnings: Vec<JoinWarning>,
}

/// Joins `files` into the assembly of `files[main]`, a part's file being the one of that name
/// ([`by_name`]). An index `main` past the list gives an empty assembly.
#[must_use]
pub fn join(files: &[ReadFile<'_>], main: usize) -> Joined {
    join_with(files, main, by_name(files))
}

/// [`join`] with the caller's own rule for which file is meant: `which` is given the file that
/// names one and what it says, and gives the index in `files`, or `None` for one not read. It
/// is asked once for each external file of each part.
pub fn join_with(
    files: &[ReadFile<'_>],
    main: usize,
    which: impl FnMut(usize, &ExternalFile) -> Option<usize>,
) -> Joined {
    let mut j = Join {
        files,
        which,
        indexed: BTreeMap::new(),
        chosen: BTreeMap::new(),
        cut: BTreeMap::new(),
        too_deep: BTreeSet::new(),
        levels: Vec::new(),
        said: BTreeSet::new(),
        full: false,
        out: Joined::default(),
    };
    if let Some(file) = files.get(main) {
        let mut open = vec![Open {
            by: None,
            file: main,
        }];
        for (root, i) in file.products.instances.iter().enumerate() {
            if i.parent.is_none() {
                let at = In {
                    file: main,
                    index: root,
                };
                if let Some(node) = j.node(at, None, Place::of(main, i.world)) {
                    j.expand(at, node, &Place::Placed(Affine::IDENTITY), true, &mut open);
                }
            }
        }
    }
    j.out
}

/// The rule of [`join`]: the file whose [`ReadFile::name`] is the location the external file
/// states ([`ExternalFile::location`]), taken from the folder of the file that names it. Both
/// are compared as text, `/` and `\` alike, with `.` and `..` steps taken; case counts, but for
/// a drive's letter. A location from a root or a drive's root stands by itself. A name
/// two files have is neither's. A marked location is matched as any other, since only names the
/// caller gave are found.
pub fn by_name<'a>(
    files: &[ReadFile<'a>],
) -> impl FnMut(usize, &ExternalFile) -> Option<usize> + use<'a> {
    let names: Vec<&'a str> = files.iter().map(|f| f.name).collect();
    let mut at: BTreeMap<String, Option<usize>> = BTreeMap::new();
    for (i, name) in names.iter().enumerate() {
        at.entry(walked("", name))
            .and_modify(|a| *a = None)
            .or_insert(Some(i));
    }
    move |from, file| {
        let from = names.get(from)?;
        // With its separator, so that a root stays one.
        let folder = from.rfind(['/', '\\']).and_then(|end| from.get(..=end));
        *at.get(&walked(folder.unwrap_or_default(), file.location().text()))?
    }
}

/// `path` from `folder`, its steps taken: `a/b` and `../c.stp` are `a/c.stp`. A path from a root
/// or from the root of a drive stands by itself, and a step up at the root stays there; a step
/// up past the start of any other path is kept.
pub(crate) fn walked(folder: &str, path: &str) -> String {
    let (mut root, path) = rooted(path);
    let mut folder = if root.is_empty() { folder } else { "" };
    if root.is_empty() {
        (root, folder) = rooted(folder);
    }
    let mut steps: Vec<&str> = Vec::new();
    for step in folder.split(['/', '\\']).chain(path.split(['/', '\\'])) {
        match step {
            "" | "." => {}
            ".." if steps.last().is_some_and(|s| *s != "..") => {
                steps.pop();
            }
            ".." if !root.is_empty() => {}
            s => steps.push(s),
        }
    }
    format!("{root}{}", steps.join("/"))
}

/// The root `path` starts from, `/` or a drive's (`C:/`, always in upper case), and the rest.
/// Without a separator after it, a drive's letter is no root (`C:x` is a place in whatever folder
/// is the drive's current one) and stays part of the name.
fn rooted(path: &str) -> (String, &str) {
    if let Some(rest) = path.strip_prefix(['/', '\\']) {
        return ("/".to_owned(), rest);
    }
    let mut chars = path.chars();
    match (chars.next(), chars.next(), chars.next()) {
        (Some(drive), Some(':'), Some('/' | '\\')) if drive.is_ascii_alphabetic() => {
            (format!("{}:/", drive.to_ascii_uppercase()), chars.as_str())
        }
        _ => (String::new(), path),
    }
}

impl Place {
    const fn of(file: usize, world: World) -> Self {
        match world {
            World::Placed(a) => Self::Placed(a),
            World::Unplaced(why) => Self::Unplaced { file, why },
        }
    }

    /// `world`, given in the frame of `file`, where that frame is at `self`. `entity` is what
    /// the file places there.
    fn then(&self, file: usize, world: World, entity: u64) -> Self {
        match (self, world) {
            (Self::Placed(outer), World::Placed(inner)) => {
                Self::of(file, composed(outer, &inner, entity))
            }
            (Self::Placed(_), unplaced) => Self::of(file, unplaced),
            (unplaced, _) => *unplaced,
        }
    }
}

/// A file's tree by instance.
struct Index<'a> {
    /// Each top-level instance with everything below it, in the tree's order.
    below: BTreeMap<usize, Rc<Vec<usize>>>,
    /// How far each instance is below its top-level one, and how far the lowest is.
    levels: Vec<usize>,
    height: BTreeMap<usize, usize>,
    /// The bodies of each instance (indices into [`ProductTree::placed`]).
    bodies: Vec<Vec<usize>>,
    /// Whether each instance has a component.
    components: Vec<bool>,
    /// The top-level instances that hold something, or all where none does.
    roots: Vec<usize>,
    /// The only root of each part number and of each name; `None` where several have it.
    by_number: BTreeMap<&'a str, Option<usize>>,
    by_name: BTreeMap<&'a str, Option<usize>>,
}

impl<'a> Index<'a> {
    fn new(tree: &'a ProductTree) -> Self {
        let n = tree.instances.len();
        let mut below: BTreeMap<usize, Vec<usize>> = BTreeMap::new();
        let mut root_of: Vec<Option<usize>> = Vec::with_capacity(n);
        let mut components = vec![false; n];
        let mut levels: Vec<usize> = Vec::with_capacity(n);
        let mut height: BTreeMap<usize, usize> = BTreeMap::new();
        for (i, instance) in tree.instances.iter().enumerate() {
            // A parent comes before its children; one that does not is a tree built by hand,
            // and its instance is under no root.
            let root = match instance.parent {
                None => Some(i),
                Some(p) => root_of.get(p).copied().flatten(),
            };
            root_of.push(root);
            let above = instance.parent.and_then(|p| levels.get(p));
            let level = above.map_or(0, |l| l + 1);
            levels.push(level);
            if let Some(r) = root {
                below.entry(r).or_default().push(i);
                let height = height.entry(r).or_default();
                *height = level.max(*height);
            }
            if let Some(c) = instance.parent.and_then(|p| components.get_mut(p)) {
                *c = true;
            }
        }
        let mut bodies = vec![Vec::new(); n];
        for (b, placed) in tree.placed.iter().enumerate() {
            if let Some(list) = bodies.get_mut(placed.instance) {
                list.push(b);
            }
        }
        let part = |r: usize| tree.instances.get(r).and_then(|i| tree.parts.get(i.part));
        let holds = |r: &usize| {
            below.get(r).is_some_and(|b| b.len() > 1)
                || bodies.get(*r).is_some_and(|b| !b.is_empty())
                || part(*r).is_some_and(|p| !p.external_files.is_empty())
        };
        let mut roots: Vec<usize> = below.keys().copied().filter(holds).collect();
        if roots.is_empty() {
            roots = below.keys().copied().collect();
        }
        let only = |key: fn(&'a Part) -> &'a str| {
            let mut only: BTreeMap<&'a str, Option<usize>> = BTreeMap::new();
            for &r in &roots {
                let key = part(r).map_or("", key).trim();
                if !key.is_empty() {
                    only.entry(key).and_modify(|o| *o = None).or_insert(Some(r));
                }
            }
            only
        };
        let (by_number, by_name) = (only(|p| &p.part_number), only(|p| &p.name));
        Self {
            below: below.into_iter().map(|(r, b)| (r, b.into())).collect(),
            levels,
            height,
            bodies,
            components,
            roots,
            by_number,
            by_name,
        }
    }

    /// The top-level instance that is `part`, if one is.
    fn root(&self, part: &Part) -> Option<usize> {
        if let [one] = self.roots[..] {
            return Some(one);
        }
        let find =
            |by: &BTreeMap<&str, Option<usize>>, key: &str| by.get(key.trim())?.as_ref().copied();
        find(&self.by_number, &part.part_number).or_else(|| find(&self.by_name, &part.name))
    }
}

/// A file being joined, and the part that names it (`None` for the main file).
#[derive(Clone, Copy)]
struct Open {
    by: Option<In>,
    file: usize,
}

/// The file joined to a part.
#[derive(Clone, Copy)]
struct Choice {
    /// The file, if one that the part names was read.
    file: Option<usize>,
    /// The top-level instance of it that is the part, if one is.
    root: Option<usize>,
    /// Whether any file the part names is stated to define its shape.
    defined: bool,
    /// Whether `file` is.
    defines: bool,
}

struct Join<'a, W> {
    files: &'a [ReadFile<'a>],
    which: W,
    /// Each file's index, made when it is first joined.
    indexed: BTreeMap<usize, Rc<Index<'a>>>,
    /// What each part met says of its files.
    chosen: BTreeMap<In, Choice>,
    /// What of a file stands below one of its top-level instances where it has only so many
    /// levels left: found once for each number.
    cut: BTreeMap<(In, usize), Rc<Vec<usize>>>,
    /// The parts whose files' several products were met too deep.
    too_deep: BTreeSet<In>,
    /// How far each instance of the assembly is below its top-level one.
    levels: Vec<usize>,
    said: BTreeSet<JoinWarning>,
    full: bool,
    out: Joined,
}

impl<'a, W: FnMut(usize, &ExternalFile) -> Option<usize>> Join<'a, W> {
    fn say(&mut self, w: JoinWarning) {
        if self.said.insert(w) {
            self.out.warnings.push(w);
        }
    }

    fn index(&mut self, file: usize) -> Option<Rc<Index<'a>>> {
        let tree = self.files.get(file)?.products;
        let index = self
            .indexed
            .entry(file)
            .or_insert_with(|| Rc::new(Index::new(tree)));
        Some(Rc::clone(index))
    }

    /// A new instance of the assembly; `None` past the limit.
    fn node(&mut self, instance: In, parent: Option<usize>, place: Place) -> Option<usize> {
        if self.out.instances.len() >= MAX_VISITS {
            self.full = true;
            self.say(JoinWarning::InstancesLeftOut);
        }
        if self.full {
            return None;
        }
        let above = parent.and_then(|p| self.levels.get(p));
        self.levels.push(above.map_or(0, |l| l + 1));
        self.out.instances.push(JoinedInstance {
            instance,
            defined_by: Vec::new(),
            parent,
            place,
        });
        Some(self.out.instances.len() - 1)
    }

    /// The levels there may still be below the instance `node`.
    fn room(&self, node: usize) -> usize {
        MAX_ASSEMBLY_DEPTH.saturating_sub(self.levels.get(node).copied().unwrap_or_default())
    }

    /// `root` and what is below it in its file, as far as `room` levels go; the parts that would
    /// be the next are said.
    fn members(
        &mut self,
        root: In,
        tree: &ProductTree,
        index: &Index<'_>,
        room: usize,
    ) -> Rc<Vec<usize>> {
        let all = index.below.get(&root.index).cloned().unwrap_or_default();
        if index.height.get(&root.index).is_none_or(|h| *h <= room) {
            return all;
        }
        if let Some(cut) = self.cut.get(&(root, room)) {
            return Rc::clone(cut);
        }
        let mut kept = Vec::new();
        for &m in all.iter() {
            match index.levels.get(m) {
                Some(level) if *level <= room => kept.push(m),
                Some(level) if *level == room + 1 => {
                    if let Some(i) = tree.instances.get(m) {
                        let part = In {
                            file: root.file,
                            index: i.part,
                        };
                        self.say(JoinWarning::ComponentTooDeep { part });
                    }
                }
                _ => {}
            }
        }
        let kept = Rc::new(kept);
        self.cut.insert((root, room), Rc::clone(&kept));
        kept
    }

    /// Puts the top-level instance `root` and, `deep`, everything below it into the assembly:
    /// `root` is the instance `node` there, and the frame of its file is at `base`. `open` is
    /// the chain of files being joined, this one last.
    fn expand(&mut self, root: In, node: usize, base: &Place, deep: bool, open: &mut Vec<Open>) {
        let Some(tree) = self.files.get(root.file).map(|f| f.products) else {
            return;
        };
        let Some(index) = self.index(root.file) else {
            return;
        };
        let members = if deep {
            let room = self.room(node);
            self.members(root, tree, &index, room)
        } else {
            Rc::new(vec![root.index])
        };
        let mut nodes: BTreeMap<usize, usize> = BTreeMap::from([(root.index, node)]);
        for &m in members.iter() {
            let Some(instance) = tree.instances.get(m) else {
                continue;
            };
            let at = In {
                file: root.file,
                index: m,
            };
            let node = if m == root.index {
                node
            } else {
                let Some(&parent) = instance.parent.and_then(|p| nodes.get(&p)) else {
                    continue;
                };
                let by = instance.by.as_ref().map_or(0, |u| u.entity);
                let place = base.then(root.file, instance.world, by);
                let Some(node) = self.node(at, Some(parent), place) else {
                    return;
                };
                nodes.insert(m, node);
                node
            };
            let bodies = index.bodies.get(m).map_or(&[][..], Vec::as_slice);
            for &b in bodies {
                let Some(placed) = tree.placed.get(b) else {
                    continue;
                };
                if self.out.bodies.len() >= MAX_PLACED {
                    self.full = true;
                    self.say(JoinWarning::BodiesLeftOut);
                    return;
                }
                self.out.bodies.push(JoinedBody {
                    body: In {
                        file: root.file,
                        index: b,
                    },
                    instance: node,
                    place: base.then(root.file, placed.world, placed.body),
                });
            }
            let Some(part) = tree.parts.get(instance.part) else {
                continue;
            };
            // What the part has in this file. A product whose components were left out above
            // still has them.
            let components = index.components.get(m) == Some(&true);
            let own = (!bodies.is_empty(), components);
            let named = In {
                file: root.file,
                index: instance.part,
            };
            self.follow(named, part, own, deep, node, open);
            if self.full {
                return;
            }
        }
    }

    /// What `part` says of its files, found at its first use: of those read, the first that
    /// defines its shape, else the first, and the product of it that is the part.
    fn choose(&mut self, at: In, part: &Part) -> Choice {
        if let Some(&chosen) = self.chosen.get(&at) {
            return chosen;
        }
        let mut read: Vec<(bool, usize)> = Vec::new();
        for f in &part.external_files {
            let Some(i) = (self.which)(at.file, f).filter(|i| *i < self.files.len()) else {
                continue;
            };
            read.push((f.defines_shape, i));
        }
        let first = read.iter().find(|f| f.0).or_else(|| read.first()).copied();
        let file = first.map(|f| f.1);
        for &(defines, other) in &read {
            if first.is_some_and(|(d, i)| d == defines && i != other) {
                self.say(JoinWarning::AlsoRead {
                    part: at,
                    file: other,
                });
            }
        }
        let choice = Choice {
            file,
            root: file
                .and_then(|f| self.index(f))
                .and_then(|index| index.root(part)),
            defined: part.external_files.iter().any(|f| f.defines_shape),
            defines: first.is_some_and(|f| f.0),
        };
        self.chosen.insert(at, choice);
        choice
    }

    /// Joins the file `part` names to its instance `node`. `own` says whether the part has
    /// bodies and components in its own file, `deep` whether it takes components at all: not
    /// where a part further up the chain of files has its own.
    fn follow(
        &mut self,
        at: In,
        part: &Part,
        (bodies, components): (bool, bool),
        deep: bool,
        node: usize,
        open: &mut Vec<Open>,
    ) {
        if part.external_files.is_empty() {
            return;
        }
        let choice = self.choose(at, part);
        let Some(file) = choice.file else {
            // A drawing of an assembly that is all here is not missed.
            if !bodies && (!components || choice.defined) {
                self.say(JoinWarning::Missing { part: at });
            }
            return;
        };
        if bodies {
            return self.say(JoinWarning::OwnBodies { part: at, file });
        }
        if choice.defined && !choice.defines {
            self.say(JoinWarning::NotTheShape { part: at, file });
        }
        if let Some(first) = open.iter().position(|o| o.file == file) {
            // Every name on the way round, this one last.
            for o in open.iter().skip(first + 1) {
                if let Some(part) = o.by {
                    self.say(JoinWarning::Loop { part, file: o.file });
                }
            }
            return self.say(JoinWarning::Loop { part: at, file });
        }
        if open.len() > MAX_ASSEMBLY_DEPTH {
            return self.say(JoinWarning::TooDeep { part: at, file });
        }
        let components = components || !deep;
        let (Some(tree), Some(index)) =
            (self.files.get(file).map(|f| f.products), self.index(file))
        else {
            return;
        };
        if index.roots.is_empty() {
            return self.say(JoinWarning::NoProduct { part: at, file });
        }
        let Some(base) = self.out.instances.get(node).map(|n| n.place) else {
            return;
        };
        open.push(Open { by: Some(at), file });
        if let Some(root) = choice.root {
            if components && index.components.get(root) == Some(&true) {
                self.say(JoinWarning::ComponentsLeftOut { part: at, file });
            }
            let root = In { file, index: root };
            if let Some(n) = self.out.instances.get_mut(node) {
                n.defined_by.push(root);
            }
            self.expand(root, node, &base, !components, open);
        } else if components {
            self.say(JoinWarning::ComponentsLeftOut { part: at, file });
        } else {
            self.say(JoinWarning::SeveralProducts { part: at, file });
            // The products are the next level; where there is none, their parts are said once.
            let room = self.room(node);
            if room == 0 && !self.too_deep.insert(at) {
                open.pop();
                return;
            }
            for &r in &index.roots {
                let world = tree.instances.get(r).map(|i| i.world);
                let Some(world) = world else { continue };
                let root = In { file, index: r };
                if room == 0 {
                    let part = tree.instances.get(r).map_or(0, |i| i.part);
                    let part = In { file, index: part };
                    self.say(JoinWarning::ComponentTooDeep { part });
                    continue;
                }
                let Some(child) = self.node(root, Some(node), base.then(file, world, 0)) else {
                    break;
                };
                self.expand(root, child, &base, true, open);
                if self.full {
                    break;
                }
            }
        }
        open.pop();
    }
}
