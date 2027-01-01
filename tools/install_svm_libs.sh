#!/bin/bash
# --------------------------------------------------------------------------- #
#    Install LIBSVM and LIBLINEAR for SVMBlock                                #
#                                                                             #
#    The LIBSVM and LIBLINEAR solvers of SVMBlock are built where the         #
#    libraries of the same name are found [see the README]: this script       #
#    installs them, one per call, chosen by --backend (libsvm or liblinear),  #
#    by the manager of the toolchain of --toolchain (by default that of the   #
#    system), as the records libsvm-pkg and liblinear-pkg of packages.tsv of  #
#    the umbrella say: the packages of the system (apt) only with --system    #
#    (when run as root on Linux), those of Homebrew always; in MSYS2, which   #
#    has no package of them, it builds them from their sources, at their      #
#    latest release (or --version), as static libraries under a prefix        #
#    ($HOME/<backend> by default). It is idempotent, and it never asks for    #
#    root:                                                                    #
#                                                                             #
#        ./install_svm_libs.sh --backend=<name> [--prefix=<dir>]              #
#                              [--version=<ver>] [--jobs=<n>] [--system]      #
#                              [--env-file=<file>] [--toolchain=<t>]          #
#                                                                             #
#    It accepts the arguments common to the installers of the modules of      #
#    SMS++ (also --jobs, which it does not use, and --prefix, --version and   #
#    --env-file, which it uses in MSYS2 only), exits with 0 when the library  #
#    is installed, 1 on failure, 2 on a wrong argument or --backend, and 3    #
#    where it installs nothing: out of Linux, macOS and MSYS2, with a manager #
#    that has no package of it, and with apt without --system, when it says   #
#    which package to install. In MSYS2 it writes the prefix (LIBSVM_ROOT,    #
#    LIBLINEAR_ROOT) into the --env-file.                                     #
#                                                                             #
#                                Donato Meoli                                 #
#                         Dipartimento di Informatica                         #
#                             Universita' di Pisa                             #
# --------------------------------------------------------------------------- #
set -Eeuo pipefail

# ----- BEGIN smspp installer helpers --------------------------------------- #
# The same in every tools/install_*.sh of the modules of SMS++, as the CI of  #
# the umbrella checks: the version marker, the set-aside of an installation   #
# replaced, the clone at a reference, the common arguments, and the           #
# toolchain [see the toolchain helpers].                                      #
# --------------------------------------------------------------------------- #

# the installation that an error puts back [see set_aside], and the one that
# it removes, if new
SMSPP_OLD=""
SMSPP_NEW=""
smspp_restore() {
  if [ -n "$SMSPP_NEW" ]; then
    rm -rf "$SMSPP_NEW"
  fi
  if [ -n "$SMSPP_OLD" ] && [ -d "${SMSPP_OLD}.old" ]; then
    rm -rf "$SMSPP_OLD"
    mv "${SMSPP_OLD}.old" "$SMSPP_OLD"
  fi
}
trap 'smspp_restore' ERR

# Whether the installation in $1 cannot be changed by this run (e.g., one
# made by root under /opt): it is then used as it is
read_only() {
  if [ -d "$1" ] && [ ! -w "$1" ]; then
    echo "$1 is not writable, so it is used as it is."
    return 0
  fi
  return 1
}

# Whether the installation in $1 is not at the version $2, i.e., whether to
# install it (again): the version is kept in its file .smspp-version, and an
# installation made before that file existed is taken to be at $2
version_differs() {
  [ -d "$1" ] || return 0
  read_only "$1" && return 1
  if [ ! -f "$1/.smspp-version" ]; then
    echo "$2" > "$1/.smspp-version"
    return 1
  fi
  [ "$(cat "$1/.smspp-version")" != "$2" ]
}

# Before an installation is made again, the old one is moved aside: it is
# removed once the new one is in place [see mark_version], and put back if
# the installation fails
set_aside() {
  SMSPP_NEW=$1
  if [ -d "$1" ]; then
    rm -rf "$1.old"
    mv "$1" "$1.old"
    SMSPP_OLD=$1
  fi
}

# The version $2 of the installation just made in $1, and the one it
# replaced removed
mark_version() {
  mkdir -p "$1"
  echo "$2" > "$1/.smspp-version"
  rm -rf "$1.old"
  SMSPP_OLD=""
  SMSPP_NEW=""
}

# Clone the repository $1 into $2, or bring the clone to the reference $3 (a
# tag or a commit, the version of deps.tsv or the one of --version),
# and say whether there is something new to build (0) or not (1)
git_at() {
  local url=$1 dir=$2 ref=$3 fresh=0 before after
  read_only "$dir" && return 1
  if [ ! -d "$dir/.git" ]; then
    SMSPP_NEW=$dir
    git clone -q "$url" "$dir"
    fresh=1
  fi
  before=$(git -C "$dir" rev-parse HEAD)
  if ! git -C "$dir" rev-parse -q --verify "${ref}^{commit}" > /dev/null
  then
    git -C "$dir" fetch -q --tags --force origin
  fi
  git -C "$dir" checkout -q --detach "${ref}^{commit}"
  git -C "$dir" submodule update -q --init --recursive
  after=$(git -C "$dir" rev-parse HEAD)
  SMSPP_NEW=""
  [ "$fresh" -eq 1 ] || [ "$before" != "$after" ]
}

# The common arguments of every installer, in $prefix, $version, $jobs,
# $system, $env_file, $backend and $toolchain, the others left in the array
# rest; an unknown one is left to the installer, which exits with 2
prefix="" version="" jobs="" system=0 env_file="" backend="" toolchain=""
rest=()
for arg in "$@"; do
  case "$arg" in
    --prefix=*) prefix="${arg#*=}" ;;
    --version=*) version="${arg#*=}" ;;
    --jobs=*) jobs="${arg#*=}" ;;
    --system) system=1 ;;
    --env-file=*) env_file="${arg#*=}" ;;
    --backend=*) backend="${arg#*=}" ;;
    --toolchain=*) toolchain="${arg#*=}" ;;
    *) rest+=( "$arg" ) ;;
  esac
done
if [ -z "$jobs" ]; then
  jobs=$(getconf _NPROCESSORS_ONLN 2>/dev/null || echo 1)
fi

# Write KEY=VALUE into the env-file, if one is given: where the dependency
# is (<NAME>_ROOT), its libraries (LIBDIR) and its programs (BINDIR)
env_out() {
  if [ -n "$env_file" ]; then
    echo "$1=$2" >> "$env_file"
  fi
}

# The toolchain of --toolchain, of SMSPP_TOOLCHAIN or the default of the
# system [see tc_default], in $toolchain, the manager of its libraries in
# $manager, and the arguments of CMake that build with it in the array
# tc_args [see tc_cmake_args]: called once the helpers of the tables are
# there, it exits with 2 on a toolchain of another system
tc_init() {
  local a
  toolchain=$(tc_default "$toolchain")
  if [ "$(tc_field "$toolchain" os)" != "$(dep_os)" ]; then
    echo "${toolchain}: no toolchain of $(dep_os) [see toolchains.tsv]" >&2
    exit 2
  fi
  manager=$(tc_manager "$toolchain")
  tc_args=()
  while IFS= read -r a; do
    tc_args+=( "$a" )
  done < <(tc_cmake_args "$toolchain")
}

# Install by the manager of the toolchain the packages of the dependencies
# $@ of packages.tsv [see pkg_install]: those of the system only with
# --system, those of Homebrew and of MSYS2 always
sys_install() {
  case "$manager" in
    "") ;;
    brew | msys2) pkg_install "$manager" "$@" ;;
    *)
      if [ "$system" -eq 1 ]; then
        pkg_install "$manager" "$@"
      fi
      ;;
  esac
}

# In MSYS2, run the installer $1 in PowerShell of the module $2 (e.g.,
# install_milp_backends.ps1 of MILPSolver) in place of this one, for what
# has a build of Windows only and needs no compiler (e.g., an MSI), and exit
# with its code: the one next to this installer, or that of
# $SMSPP_INSTALLERS_REF (develop by default) of the repository of the
# module, with the common arguments, the paths and the tables in the form of
# Windows, and the paths it writes into the env-file in the mixed one
run_ps1() {
  local script=$1 module=$2 here ps1 ps url env="" rc=0 k v args=()
  here=$(cd "$(dirname "${BASH_SOURCE[0]:-.}")" 2> /dev/null && pwd)
  ps1="${here}/${script}"
  if [ ! -f "$ps1" ]; then
    url="https://gitlab.com/smspp/$(echo "$module" | tr '[:upper:]' \
           '[:lower:]')/-/raw/${SMSPP_INSTALLERS_REF:-develop}/tools"
    ps1="$(mktemp -d)/${script}"
    curl -fsSL -o "$ps1" "${url}/${script}"
  fi
  ps=$(command -v pwsh.exe || command -v powershell.exe)
  [ -z "$prefix" ] || args+=( -Prefix "$(cygpath -w "$prefix")" )
  [ -z "$version" ] || args+=( -Version "$version" )
  [ -z "$backend" ] || args+=( -Backend "$backend" )
  if [ -n "$env_file" ]; then
    env=$(mktemp)
    args+=( -EnvFile "$(cygpath -w "$env")" )
  fi
  SMSPP_DEPS=$(cygpath -w "${SMSPP_DEPS:-/}") \
  SMSPP_TOOLCHAINS=$(cygpath -w "${SMSPP_TOOLCHAINS:-/}") \
  SMSPP_PACKAGES=$(cygpath -w "${SMSPP_PACKAGES:-/}") \
    "$ps" -NoProfile -ExecutionPolicy Bypass -File "$(cygpath -w "$ps1")" \
          -Toolchain "$toolchain" -Jobs "$jobs" "${args[@]}" || rc=$?
  if [ -n "$env" ]; then
    while IFS='=' read -r k v; do
      v=${v%$'\r'}
      env_out "$k" "$(cygpath -m "$v")"
    done < "$env"
    rm -f "$env"
  fi
  exit "$rc"
}
# ----- END smspp installer helpers ----------------------------------------- #

# ----- BEGIN smspp deps helpers -------------------------------------------- #
# The same in INSTALL.sh and in every tools/install_*.sh of the modules of    #
# SMS++, as the CI of the umbrella checks: the version and the file of a      #
# dependency, read from deps.tsv of the umbrella [see its head].              #
# --------------------------------------------------------------------------- #

# deps.tsv: $SMSPP_DEPS, the one of the checkout that this script is in, or
# the one of the develop of the umbrella, downloaded
if [ -z "${SMSPP_DEPS:-}" ] || [ ! -f "${SMSPP_DEPS:-}" ]; then
  SMSPP_DEPS=""
  smspp_here=$(cd "$(dirname "${BASH_SOURCE[0]:-.}")" 2> /dev/null && pwd)
  for smspp_f in "${smspp_here}/deps.tsv" "${smspp_here}/../../deps.tsv"; do
    if [ -f "$smspp_f" ]; then
      SMSPP_DEPS="$(cd "$(dirname "$smspp_f")" && pwd)/deps.tsv"
      break
    fi
  done
  if [ -z "$SMSPP_DEPS" ]; then
    SMSPP_DEPS=$(mktemp)
    curl -fsL -o "$SMSPP_DEPS" \
         https://gitlab.com/smspp/smspp-project/-/raw/develop/deps.tsv ||
      { rm -f "$SMSPP_DEPS"; SMSPP_DEPS=""; }
  fi
  export SMSPP_DEPS
fi

# The field $2 (name, kind, source, tag, cap, fallback, linux, macos or
# windows) of the record $1 of deps.tsv, nothing if it is "-"
dep_field() {
  local n
  case "$2" in
    name) n=1 ;; kind) n=2 ;; source) n=3 ;; tag) n=4 ;; cap) n=5 ;;
    fallback) n=6 ;; linux) n=7 ;; macos) n=8 ;; windows) n=9 ;;
    *) return 1 ;;
  esac
  [ -n "${SMSPP_DEPS:-}" ] || return 0
  awk -v d="$1" -v n="$n" '
    sub( /\\$/ , "" ) { line = line $0 " " ; next }
    { $0 = line $0 ; line = "" }
    $1 == d { if( $n != "-" ) print $n ; exit }' "$SMSPP_DEPS"
}

# The system: linux, macos or windows
dep_os() {
  case "$(uname -s)" in
    Darwin) echo macos ;;
    MINGW* | MSYS* | CYGWIN*) echo windows ;;
    *) echo linux ;;
  esac
}

# The template $2 of the record $1 for the version $3, with the other
# {<key>} given as key=value by the arguments after it [see deps.tsv]
dep_expand() {
  local d=$1 s=$2 v=${3:-} re cap tag kv key
  shift 2
  [ $# -gt 0 ] && shift
  re=$(dep_field "$d" tag)
  cap=$(dep_field "$d" cap)
  tag=$v
  if [ -n "$re" ] && [ -n "$v" ]; then
    tag=${re#^}
    tag=${tag%\$}
    tag="${tag%%(*}${v}${tag#*)}"
    tag=${tag//\\/}
  fi
  s=${s//\{v\}/$v}
  s=${s//\{tag\}/$tag}
  s=${s//\{cap\}/$cap}
  s=${s//\{vnodot\}/${v//./}}
  for kv in "$@"; do
    s=${s//\{${kv%%=*}\}/${kv#*=}}
  done
  re='\{([a-z0-9-]+)\}'
  while [[ $s =~ $re ]]; do
    key=${BASH_REMATCH[1]}
    s=${s//\{$key\}/$(dep_field "$key" source)}
  done
  echo "$s"
}

# The repository or the address of the record $1
dep_source() {
  dep_expand "$1" "$(dep_field "$1" source)" ""
}

# The address of the file of the record $1 at the version $2 for this
# system, with the {<key>} given as key=value by the arguments after it
dep_url() {
  local d=$1 v=$2 t
  shift 2
  t=$(dep_field "$d" "$(dep_os)")
  [ -n "$t" ] || return 0
  dep_expand "$d" "$t" "$v" "$@"
}

# Whether the address $1 answers
dep_answers() {
  curl -fsIL --max-time 60 -o /dev/null "$1" 2> /dev/null
}

# The version of the record $1 to install: the latest [see deps.tsv], or
# its fallback if the latest cannot be read or has no file for this system;
# the arguments after $1 are the {<key>} of its file, as key=value, and
# $DEP_CAP, if set, is the cap in place of that of the record
dep_version() {
  local d=$1 kind src re cap fb v="" t n
  shift
  kind=$(dep_field "$d" kind)
  src=$(dep_source "$d")
  re=$(dep_field "$d" tag)
  cap=${DEP_CAP:-$(dep_field "$d" cap)}
  fb=$(dep_field "$d" fallback)
  case "$kind" in
    release)
      t=$(curl -fsSIL --max-time 60 -o /dev/null -w '%{url_effective}' \
               "https://github.com/${src}/releases/latest" 2> /dev/null ||
          true)
      t=${t##*/tag/}
      if [[ $t =~ $re ]]; then
        v=${BASH_REMATCH[1]:-$t}
      fi
      ;;
    tag)
      for t in $(git ls-remote --tags --refs --sort=-v:refname "$src" \
                   2> /dev/null | sed 's|^.*refs/tags/||' |
                   grep -E "$re" || true); do
        [[ $t =~ $re ]] || continue
        t=${BASH_REMATCH[1]:-$t}
        if [ -z "$cap" ] || [ "${t#"$cap".}" != "$t" ]; then
          v=$t
          break
        fi
      done
      ;;
    probe)
      v=$fb
      n=0
      if [ "${fb%.*}" = "$cap" ]; then
        n=${fb##*.}
      fi
      while dep_answers "$(dep_url "$d" "${cap}.$((n + 1))" "$@")"; do
        n=$((n + 1))
        v="${cap}.${n}"
      done
      ;;
    text)
      t=$(curl -fsSL --max-time 60 "$src" 2> /dev/null | tr -d '[:space:]' ||
          true)
      if [ "${t%.*}" = "$cap" ]; then
        v=$t
      fi
      ;;
    commit) v=$fb ;;
  esac
  # a version whose file for this system is not there is not taken
  if [ -n "$v" ] && [ "$v" != "$fb" ] && [ "$kind" != probe ]; then
    t=$(dep_url "$d" "$v" "$@")
    if [ -n "$t" ] && ! dep_answers "$t"; then
      v=""
    fi
  fi
  echo "${v:-$fb}"
}
# ----- END smspp deps helpers ---------------------------------------------- #

# ----- BEGIN smspp toolchain helpers --------------------------------------- #
# The same in INSTALL.sh and in every tools/install_*.sh of the modules of    #
# SMS++, as the CI of the umbrella checks: the fields of a toolchain, and the #
# packages that give a dependency with a package manager, read from           #
# toolchains.tsv and packages.tsv of the umbrella [see their heads].          #
# --------------------------------------------------------------------------- #

# toolchains.tsv and packages.tsv: $SMSPP_TOOLCHAINS and $SMSPP_PACKAGES,
# those of the checkout that this script is in, or those of the develop of
# the umbrella, downloaded
for smspp_t in TOOLCHAINS PACKAGES; do
  smspp_v="SMSPP_${smspp_t}"
  smspp_n="$(echo "$smspp_t" | tr '[:upper:]' '[:lower:]').tsv"
  if [ -z "${!smspp_v:-}" ] || [ ! -f "${!smspp_v:-}" ]; then
    printf -v "$smspp_v" '%s' ""
    smspp_here=$(cd "$(dirname "${BASH_SOURCE[0]:-.}")" 2> /dev/null && pwd)
    for smspp_f in "${smspp_here}/${smspp_n}" "${smspp_here}/../../${smspp_n}"
    do
      if [ -f "$smspp_f" ]; then
        printf -v "$smspp_v" '%s' \
               "$(cd "$(dirname "$smspp_f")" && pwd)/${smspp_n}"
        break
      fi
    done
    if [ -z "${!smspp_v}" ]; then
      smspp_f=$(mktemp)
      if curl -fsL -o "$smspp_f" \
              "https://gitlab.com/smspp/smspp-project/-/raw/develop/${smspp_n}"
      then
        printf -v "$smspp_v" '%s' "$smspp_f"
      else
        rm -f "$smspp_f"
      fi
    fi
    export "${smspp_v?}"
  fi
done

# The field $3 (a number) of the record $2 of the table $1, nothing if it is
# "-"; with $2 empty, the field $3 of every record whose field $4 is one of
# the words $5 separated by "|"
tc_record() {
  [ -n "$1" ] && [ -f "$1" ] || return 0
  awk -v d="$2" -v n="$3" -v k="${4:-0}" -v w="${5:-}" '
    sub( /\\$/ , "" ) { line = line $0 " " ; next }
    { $0 = line $0 ; line = "" }
    /^[[:space:]]*(#|$)/ { next }
    d == "" { if( $k ~ "^(" w ")$" ) print $n ; next }
    $1 == d { if( $n != "-" ) print $n ; exit }' "$1"
}

# The field $2 (key, os, manager, cc, cxx, generator, modules, bootstrap or
# tools) of the toolchain $1 of toolchains.tsv, nothing if it is "-"
tc_field() {
  local n
  case "$2" in
    key) n=1 ;; os) n=2 ;; manager) n=3 ;; cc) n=4 ;; cxx) n=5 ;;
    generator) n=6 ;; modules) n=7 ;; bootstrap) n=8 ;; tools) n=9 ;;
    *) return 1 ;;
  esac
  tc_record "${SMSPP_TOOLCHAINS:-}" "$1" "$n"
}

# The toolchains of the system $1 (linux, macos or windows), its default
# first
tc_keys() {
  tc_record "${SMSPP_TOOLCHAINS:-}" "" 1 2 "$1"
}

# The toolchain $1, or else SMSPP_TOOLCHAIN in the environment, or else the
# first toolchain of the system [see dep_os], its default
tc_default() {
  local t=${1:-${SMSPP_TOOLCHAIN:-}}
  if [ -z "$t" ]; then
    t=$(tc_keys "$(dep_os)")
    t=${t%%$'\n'*}
  fi
  echo "$t"
}

# The package manager of the libraries of the toolchain $1: its field
# manager, or on Linux that of the distribution, apt on Debian, Ubuntu and
# their derivatives (as SMSPP_DISTRO, or else the ID and ID_LIKE of
# /etc/os-release, say), and nothing on another one
tc_manager() {
  local m id="" like=""
  m=$(tc_field "$1" manager)
  if [ -z "$m" ] && [ "$(tc_field "$1" os)" = linux ]; then
    if [ -n "${SMSPP_DISTRO:-}" ]; then
      id=$SMSPP_DISTRO
    elif [ -f /etc/os-release ]; then
      id=$(. /etc/os-release && echo "${ID:-}")
      like=$(. /etc/os-release && echo "${ID_LIKE:-}")
    fi
    case " ${id} ${like} " in
      *" debian "* | *" ubuntu "*) m=apt ;;
    esac
  fi
  echo "$m"
}

# The field $2 (name, role, modules, dir, windir, license, users, or a
# manager: apt, aur, msys2, brew, choco, vcpkg) of the dependency $1 of
# packages.tsv, nothing if it is "-"
pkg_field() {
  local n
  case "$2" in
    name) n=1 ;; role) n=2 ;; apt) n=3 ;; aur) n=4 ;; msys2) n=5 ;;
    brew) n=6 ;; choco) n=7 ;; vcpkg) n=8 ;; modules) n=9 ;; dir) n=10 ;;
    windir) n=11 ;; license) n=12 ;; users) n=13 ;;
    *) return 1 ;;
  esac
  tc_record "${SMSPP_PACKAGES:-}" "$1" "$n"
}

# The dependencies of the role $1 (tool, core, dep, opt, build or package,
# or some of them separated by "|") of packages.tsv, in the order of its
# records
pkg_names() {
  tc_record "${SMSPP_PACKAGES:-}" "" 1 2 "$1"
}

# What the manager $2 gives of the dependency $1: the names of its packages
# separated by ",", + if nothing is to be installed, @<Module>/<what>
# [:<backend>] if an installer installs it, and nothing if it is not
# available [see packages.tsv]
pkg_name() {
  pkg_field "$1" "$2"
}

# The packages that the manager $1 installs for the dependencies $2, $3,
# ..., one per line: those that an installer installs, and those that the
# manager does not have, are left out, and on msys2 each has the prefix of
# the environment, but a package msys:<name> of the environment MSYS (e.g.,
# make), which is <name>
pkg_list() {
  local m=$1 d p
  shift
  for d in "$@"; do
    p=$(pkg_name "$d" "$m")
    case "$p" in
      "" | + | @*) continue ;;
    esac
    for p in ${p//,/ }; do
      if [ "$m" = msys2 ]; then
        case "$p" in
          msys:*) p=${p#msys:} ;;
          *) p="${MINGW_PACKAGE_PREFIX:-}-${p}" ;;
        esac
      fi
      echo "$p"
    done
  done
}

# Installs by the manager $1 the packages of the dependencies $2, $3, ...
# [see pkg_list], as root by sudo where the manager is that of the system
# and this script does not run as root; a package cask:<name> of Homebrew
# is the cask <name>
pkg_install() {
  local m=$1 p pkgs=() sudo="" formulae=() casks=()
  shift
  while IFS= read -r p; do
    pkgs+=( "$p" )
  done < <(pkg_list "$m" "$@")
  [ "${#pkgs[@]}" -gt 0 ] || return 0
  if [ "$m" = apt ] && [ "$(id -u)" -ne 0 ]; then
    sudo="sudo"
  fi
  case "$m" in
    apt)
      if [ -z "${smspp_apt_updated:-}" ]; then
        $sudo apt-get update -q
        smspp_apt_updated=1
      fi
      $sudo apt-get install -y -q "${pkgs[@]}"
      ;;
    msys2) pacman -S --needed --noconfirm "${pkgs[@]}" ;;
    brew)
      for p in "${pkgs[@]}"; do
        case "$p" in
          cask:*) casks+=( "${p#cask:}" ) ;;
          *) formulae+=( "$p" ) ;;
        esac
      done
      if [ "${#formulae[@]}" -gt 0 ]; then
        brew install "${formulae[@]}"
      fi
      if [ "${#casks[@]}" -gt 0 ]; then
        brew install --cask "${casks[@]}"
      fi
      ;;
    *)
      echo "pkg_install: $m is not a manager that installs packages" >&2
      return 1
      ;;
  esac
}

# The path $1 as the programs of the toolchain take it: on MSYS2, whose
# compilers and CMake are programs of Windows, in the mixed form of cygpath
# (e.g., C:/msys64/opt), which its shell takes too, elsewhere as it is
tc_path() {
  if [ -n "$1" ] && command -v cygpath > /dev/null 2>&1; then
    cygpath -m "$1"
  else
    echo "$1"
  fi
}

# The arguments of CMake, one per line, that make it build with the
# toolchain $1: its generator and its compilers [see toolchains.tsv]
tc_cmake_args() {
  local g c
  g=$(tc_field "$1" generator)
  case "$g" in
    "" | vs*) ;;
    *) printf '%s\n' -G "$g" ;;
  esac
  c=$(tc_field "$1" cc)
  [ -z "$c" ] || echo "-DCMAKE_C_COMPILER=$c"
  c=$(tc_field "$1" cxx)
  [ -z "$c" ] || echo "-DCMAKE_CXX_COMPILER=$c"
}
# ----- END smspp toolchain helpers ----------------------------------------- #

# the toolchain [see tc_init]
tc_init

if [ "${#rest[@]}" -gt 0 ]; then
  echo "unknown argument: ${rest[0]}" >&2
  exit 2
fi
case "$backend" in
  libsvm) name=LIBSVM ;;
  liblinear) name=LIBLINEAR ;;
  "") echo "no --backend given" >&2; exit 2 ;;
  *) echo "unknown backend: ${backend}" >&2; exit 2 ;;
esac
# In MSYS2, which has no package of either, the library from its source at
# its latest release [see deps.tsv of the umbrella], built by the compilers
# of the toolchain into a static library in lib/ of the prefix, with its
# header in include/libsvm or include/liblinear, where SVMBlock looks for it
build_msys2() {
  local ver cc cxx src objs=() f c
  ver=${version:-$(dep_version "$backend")}
  prefix=$(tc_path "${prefix:-$HOME/$backend}")
  prefix=${prefix%/}
  cc=$(tc_field "$toolchain" cc)
  cxx=$(tc_field "$toolchain" cxx)
  src="${prefix}/src"
  mkdir -p "$prefix"
  echo "Installing or updating ${name} ${ver}..."
  if git_at "https://github.com/cjlin1/${backend}.git" "$src" "v${ver}"; then
    cd "$src"
    mkdir -p "${prefix}/lib" "${prefix}/include/${backend}"
    if [ "$backend" = libsvm ]; then
      "${cxx:-g++}" -O2 -c svm.cpp -o svm.o
      objs=( svm.o )
      cp svm.h "${prefix}/include/libsvm/"
      f=svm
    else
      "${cxx:-g++}" -O2 -c linear.cpp -o linear.o
      "${cxx:-g++}" -O2 -c newton.cpp -o newton.o
      objs=( linear.o newton.o )
      for c in blas/*.c; do
        "${cc:-gcc}" -O2 -c "$c" -o "${c%.c}.o"
        objs+=( "${c%.c}.o" )
      done
      cp linear.h "${prefix}/include/liblinear/"
      f=linear
    fi
    rm -f "${prefix}/lib/lib${f}.a"
    ar rcs "${prefix}/lib/lib${f}.a" "${objs[@]}"
  else
    echo "${name} already at ${ver}."
  fi
  case "$backend" in
    libsvm) env_out LIBSVM_ROOT "$prefix" ;;
    liblinear) env_out LIBLINEAR_ROOT "$prefix" ;;
  esac
}

os=$(uname)
case "$os" in
  MINGW* | MSYS*) os=MSYS2 ;;
esac
if [ "$os" = "MSYS2" ]; then
  build_msys2
  exit 0
fi
if [ "$os" != "Linux" ] && [ "$os" != "Darwin" ]; then
  echo "${name} is not installed on ${os}." >&2
  exit 3
fi
# the record of the package of the library
package=$(pkg_list "$manager" "${backend}-pkg")
if [ -z "$package" ]; then
  echo "No package of ${name} for the toolchain ${toolchain}." >&2
  exit 3
elif [ "$manager" = apt ] && [ "$system" -eq 0 ]; then
  echo "Without --system the packages of the system are not installed:" \
       "${name} is ${package}." >&2
  exit 3
fi
echo "Installing ${name} by ${manager}..."
sys_install "${backend}-pkg"
