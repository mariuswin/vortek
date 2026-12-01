use super::syntax::{Item, TokenKind, Value};
use super::*;

const FV_SOLUTION: &str = r#"/*--------------------------------*- C++ -*----------------------------------*\
| Written for the tests.                                                      |
\*---------------------------------------------------------------------------*/
FoamFile
{
    version     2.0;
    format      ascii;
    class       dictionary;
    object      fvSolution;
}
// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

solvers
{
    p
    {
        solver          GAMG;
        tolerance       1e-07;
        relTol          0.05;
    }

    "(U|k|omega)"
    {
        solver          smoothSolver;
        smoother        symGaussSeidel;
        tolerance       1e-08;
        relTol          0.1;
    }

    "(U|k|omega)Final"
    {
        $U;
        relTol          0;
    }
}

SIMPLE
{
    nNonOrthogonalCorrectors 1;
    consistent      yes;
    residualControl
    {
        p               1e-5;
        U               1e-6;
    }
}

relaxationFactors
{
    equations
    {
        U               0.9; // tuned on the sphere
        ".*"            0.7;
    }
}

// ************************************************************************* //
"#;

/// Syntax that real files use, each of which must print back unchanged.
const TRICKY: &[&str] = &[
    "div(phi,U)      bounded Gauss linearUpwind grad(U);\n",
    "div((nuEff*dev2(T(grad(U))))) Gauss linear;\n",
    "libs(utilityFunctionObjects);\n",
    "value nonuniform List<vector> 2((0 0 0) (1 1 1));\n",
    "value nonuniform List<scalar> 3(1 2 3);\n",
    "nu [0 2 -1 0 0 0 0] 1.5e-05;\n",
    "dims [m^2/s];\n",
    "#includeEtc \"caseDicts/setConstraintTypes\"\n",
    "#include \"initialConditions\"\nU $internalField;\n",
    "boundaryField\n{\n    #includeEtc \"caseDicts/setConstraintTypes\"   // constraints\n    inlet { type fixedValue; value $internalField; }\n}\n",
    "minX #eval{ 0.5*$width - 0.5*$gap };\n",
    "nInlet  #eval #{ round($lenInlet / $cellWidth) #};\n",
    "vertices #codeStream\n{\n    codeInclude #{ #include \"pointField.H\" #};\n    code #{ os << pointField(10); #};\n};\n",
    "#if ${USE_ARC:-true}\na 1;\n#else\na 2;\n#endif\n",
    "#remove ( \"r(Inner|Outer).*\"  \"[xy](min|max)\" )\n",
    "#remove\n(\n    a\n    b\n)\n",
    "functions\n{\n    #includeFunc components(U)\n    #includeFunc streamlines\n}\n",
    "blocks ( hex (0 1 2 3 4 5 6 7) ( $/domain/xCells ${yCells} 10 ) simpleGrading (1 1 1) );\n",
    "outer { name x; $newFromPatch }\n",
    "s \"a \\\"quoted\\\" string\";\n",
    "/* block * comment */ a /* inline */ 1; // end\n",
    "3\n(\n    inlet\n    {\n        type patch;\n        nFaces 10;\n    }\n)\n",
    "(\n    (0 0 0)\n    (1 0 0)\n)\n",
    "FoamFile { version 2.0; };\n",
    "a 1;;\n",
    "#message { block ${FOAM_API:-unset} }\n",
    "foamApi using #word \"_ ${FOAM_API:-unset}\" version;\n",
    "#default x 10;\n",
    "key;\nempty {}\n",
    "regions ( { a 1; } { b 2; } );\n",
    "crlf 1;\r\nnext { a 2; }\r\n",
    "no newline at the end 1;",
    "",
    "   \n// only a comment\n",
    "unicode \"Grüße\" µ;\n",
    "#if 0\nhalf written { a\n#endif\nb 1;\n",
    "#ifeq $a 1\nx 1;\n#else\nx 2; } // broken on purpose\n#endif\n",
    "d\n{\n    #if 0\n    old \"unclosed;\n    #endif\n    a 1;\n}\n",
];

fn parse(src: &str) -> Document {
    Document::parse(src).unwrap_or_else(|e| panic!("{e}\n---\n{src}"))
}

fn replace_once(text: &str, from: &str, to: &str) -> String {
    assert_eq!(text.matches(from).count(), 1, "`{from}` is not in the text exactly once");
    text.replacen(from, to, 1)
}

#[test]
fn fv_solution_prints_back_unchanged() {
    assert_eq!(parse(FV_SOLUTION).to_string(), FV_SOLUTION);
}

#[test]
fn tricky_syntax_prints_back_unchanged() {
    for src in TRICKY {
        assert_eq!(&parse(src).to_string(), src);
    }
}

#[test]
fn directives_are_read_as_openfoam_does() {
    let doc = parse("#if ${USE_ARC:-true}\na 1;\n#else\na 2;\n#endif\n");
    let kinds: Vec<&str> = doc
        .body()
        .items
        .iter()
        .map(|item| match item {
            Item::Directive(d) => doc.token_text(&d.name),
            Item::Entry(_) => "entry",
            _ => "other",
        })
        .collect();
    assert_eq!(kinds, ["#if", "entry", "#else", "entry", "#endif"]);
    let Item::Directive(d) = &doc.body().items[0] else { unreachable!() };
    assert_eq!(doc.token_text(d.args.as_ref().unwrap()), "${USE_ARC:-true}");

    // #eval takes its braces as raw text; #codeStream a real dictionary.
    let doc = parse("x #eval{ 2*$y };\nv #codeStream { code #{ os << 1; #}; };\n");
    let x = doc.get("x").unwrap();
    assert!(matches!(&x.values[1], Value::Token(t) if t.kind == TokenKind::Raw));
    let v = doc.get("v").unwrap();
    assert!(matches!(&v.values[..], [Value::Token(_), Value::Dict(_)]));
    assert!(v.end.is_some());

    // A list file: a count and a list, no `;`.
    let doc = parse("1\n(\n    inlet { type patch; }\n)\n");
    let Item::Entry(e) = &doc.body().items[0] else { unreachable!() };
    assert!(matches!(&e.values[..], [Value::List(_)]) && e.end.is_none());
}

#[test]
fn an_if_block_that_does_not_parse_is_kept_whole() {
    let src = "#if 0\nhalf written { a\n#if 1\n#endif\n#endif\nb 1;\n";
    let doc = parse(src);
    let items = &doc.body().items;
    assert_eq!(items.len(), 2);
    let Item::Opaque(t) = &items[0] else { panic!("{:?}", items[0]) };
    assert_eq!(doc.token_text(t), "#if 0\nhalf written { a\n#if 1\n#endif\n#endif");
    assert_eq!(doc.value_text(doc.get("b").unwrap()), "1");

    // One that parses keeps its entries.
    let doc = parse("#if 0\na 1;\n#endif\n");
    assert!(matches!(doc.body().items[1], Item::Entry(_)));

    // A dictionary holding an opaque block survives being set to itself.
    let src = "d\n{\n    #if 0\n    old \"unclosed;\n    #endif\n    a 1;\n}\n";
    let doc = parse(src);
    let mut copy = parse("d 0;\n");
    copy.set("d", &doc.value_text(doc.get("d").unwrap())).unwrap();
    assert_eq!(diff(&doc, &copy), vec![]);
    assert!(Document::parse("#if 0\nx {\n").is_err());
}

#[test]
fn get_finds_entries_by_path() {
    let doc = parse(FV_SOLUTION);
    let value = |path| doc.value_text(doc.get(path).unwrap_or_else(|| panic!("no {path}")));
    assert_eq!(value("solvers/p/tolerance"), "1e-07");
    assert_eq!(value("solvers/(U|k|omega)Final/relTol"), "0");
    assert_eq!(value("relaxationFactors/equations/U"), "0.9");
    assert_eq!(value("relaxationFactors/equations/.*"), "0.7");
    assert_eq!(value("SIMPLE/residualControl"), "{ p 1e-5; U 1e-6; }");
    assert!(doc.get("solvers/missing").is_none());
    assert!(doc.get("solvers/p/tolerance/deeper").is_none());
}

#[test]
fn a_repeated_key_counts_once_the_last() {
    let doc = parse("a 1;\na 2;\n");
    assert_eq!(doc.value_text(doc.get("a").unwrap()), "2");
}

#[test]
fn set_keeps_layout_and_comments() {
    let mut doc = parse(FV_SOLUTION);
    doc.set("relaxationFactors/equations/U", "0.5;").unwrap();
    assert_eq!(doc.to_string(), replace_once(FV_SOLUTION, "U               0.9; //", "U               0.5; //"));
}

#[test]
fn set_adds_an_entry_indented_like_its_neighbours() {
    let mut doc = parse(FV_SOLUTION);
    doc.set("SIMPLE/pRefCell", "0").unwrap();
    let expected = replace_once(
        FV_SOLUTION,
        "        U               1e-6;\n    }\n}",
        "        U               1e-6;\n    }\n    pRefCell        0;\n}",
    );
    assert_eq!(doc.to_string(), expected);
}

#[test]
fn set_creates_missing_dictionaries() {
    let mut doc = parse(FV_SOLUTION);
    doc.set("PIMPLE/nOuterCorrectors", "2").unwrap();
    let expected = replace_once(
        FV_SOLUTION,
        "    }\n}\n\n// ****",
        "    }\n}\n\nPIMPLE\n{\n    nOuterCorrectors 2;\n}\n\n// ****",
    );
    assert_eq!(doc.to_string(), expected);
    assert_eq!(doc.value_text(doc.get("PIMPLE/nOuterCorrectors").unwrap()), "2");
}

#[test]
fn set_replaces_a_dictionary_with_a_formatted_one() {
    let mut doc = parse(FV_SOLUTION);
    doc.set("solvers/p", "{ solver PCG; preconditioner DIC; tolerance 1e-06; }").unwrap();
    let old = "    p\n    {\n        solver          GAMG;\n        tolerance       1e-07;\n        relTol          0.05;\n    }";
    let new = "    p\n    {\n        solver          PCG;\n        preconditioner  DIC;\n        tolerance       1e-06;\n    }";
    assert_eq!(doc.to_string(), replace_once(FV_SOLUTION, old, new));
}

#[test]
fn set_switches_between_dictionary_and_value() {
    let mut doc = parse("a\n{\n    b 1;\n}\n");
    assert_eq!(doc.set("a/b/c", "2"), Err(EditError::NotADict { path: "a/b".into() }));
    doc.set("a", "5").unwrap();
    assert_eq!(doc.to_string(), "a               5;\n");
    doc.set("a", "{ b 1; }").unwrap();
    assert_eq!(doc.to_string(), "a\n{\n    b               1;\n}\n");
}

#[test]
fn set_opens_an_empty_one_line_dictionary() {
    let mut doc = parse("inlet {}\n");
    doc.set("inlet/type", "zeroGradient").unwrap();
    assert_eq!(doc.to_string(), "inlet {\n    type            zeroGradient;\n}\n");
}

#[test]
fn set_quotes_keys_that_are_not_words() {
    let mut doc = parse("solvers\n{\n}\n");
    doc.set_path(&["solvers", "(U|k)Final", "relTol"], "0").unwrap();
    assert_eq!(doc.to_string(), "solvers\n{\n    \"(U|k)Final\"\n    {\n        relTol          0;\n    }\n}\n");
    assert!(doc.get_path(&["solvers", "(U|k)Final", "relTol"]).is_some());
}

#[test]
fn set_keeps_crlf_line_ends() {
    let mut doc = parse("a\r\n{\r\n    b 1;\r\n}\r\n");
    doc.set("a/c", "2").unwrap();
    assert_eq!(doc.to_string(), "a\r\n{\r\n    b 1;\r\n    c               2;\r\n}\r\n");
}

#[test]
fn bad_values_are_refused_and_change_nothing() {
    let mut doc = parse(FV_SOLUTION);
    for bad in ["(1 2", "a; b 2", "{ a 1; } b", "\"open", "}"] {
        let result = doc.set("SIMPLE/x", bad);
        assert!(matches!(result, Err(EditError::BadValue { .. })), "{bad}: {result:?}");
    }
    assert_eq!(doc.set("", "1"), Err(EditError::EmptyPath));
    assert_eq!(doc.to_string(), FV_SOLUTION);
}

#[test]
fn remove_takes_the_entry_with_its_lead() {
    let mut doc = parse(FV_SOLUTION);
    assert!(doc.remove("solvers/(U|k|omega)Final"));
    let block = "\n\n    \"(U|k|omega)Final\"\n    {\n        $U;\n        relTol          0;\n    }";
    assert_eq!(doc.to_string(), replace_once(FV_SOLUTION, block, ""));
    assert!(!doc.remove("solvers/(U|k|omega)Final"));
    assert!(!doc.remove("missing/deeper"));
    assert!(!doc.remove(""));
}

#[test]
fn diff_ignores_layout_and_comments() {
    let edited = FV_SOLUTION
        .replace("        relTol          0.05;", "        relTol 0.05; // why not")
        .replace("// * * *", "// a different banner * * *");
    assert_eq!(diff(&parse(FV_SOLUTION), &parse(&edited)), vec![]);
}

fn summary(changes: Vec<Change>) -> Vec<(String, ChangeKind)> {
    changes.into_iter().map(|c| (c.path_text(), c.kind)).collect()
}

#[test]
fn diff_finds_changed_entries() {
    let edited = FV_SOLUTION
        .replace("U               0.9;", "U               0.5;")
        .replace("        smoother        symGaussSeidel;\n", "")
        .replace("    consistent      yes;\n", "    consistent      yes;\n    pRefCell        0;\n");
    assert_eq!(
        summary(diff(&parse(FV_SOLUTION), &parse(&edited))),
        vec![
            ("solvers/(U|k|omega)/smoother".into(), ChangeKind::Removed { old: "symGaussSeidel".into() }),
            ("SIMPLE/pRefCell".into(), ChangeKind::Added { new: "0".into() }),
            ("relaxationFactors/equations/U".into(), ChangeKind::Modified { old: "0.9".into(), new: "0.5".into() }),
        ]
    );
}

#[test]
fn diff_merges_repeated_dictionaries_like_openfoam() {
    let split = parse("d { x 1; }\nd { y 2; x 3; }\n");
    let merged = parse("d { x 3; y 2; }\n");
    assert_eq!(diff(&split, &merged), vec![]);
}

#[test]
fn diff_keys_directives_by_their_text() {
    let with = parse(
        "boundaryField\n{\n    #includeEtc \"caseDicts/setConstraintTypes\"\n    inlet { type zeroGradient; }\n}\n",
    );
    let without = parse("boundaryField\n{\n    inlet { type zeroGradient; }\n}\n");
    assert_eq!(
        summary(diff(&with, &without)),
        vec![(
            "boundaryField/#includeEtc \"caseDicts/setConstraintTypes\"".into(),
            ChangeKind::Removed { old: String::new() }
        )]
    );
}

#[test]
fn changes_replayed_with_set_and_remove_give_the_edited_file() {
    let base = parse(FV_SOLUTION);
    let edited = parse(
        &FV_SOLUTION
            .replace("U               0.9;", "U               0.5;")
            .replace("        smoother        symGaussSeidel;\n", "")
            .replace(
                "SIMPLE\n{",
                "PIMPLE\n{\n    nOuterCorrectors 2;\n    residualControl { p { tolerance 1e-4; } }\n}\n\nSIMPLE\n{",
            )
            .replace(
                "        relTol          0.05;",
                "        relTol          0.01;\n        smoother        GaussSeidel;",
            ),
    );
    let mut replayed = base.clone();
    for change in diff(&base, &edited) {
        let path: Vec<&str> = change.path.iter().map(String::as_str).collect();
        match change.kind {
            ChangeKind::Added { new } | ChangeKind::Modified { new, .. } => replayed.set_path(&path, &new).unwrap(),
            ChangeKind::Removed { .. } => assert!(replayed.remove_path(&path)),
        }
    }
    assert_eq!(diff(&edited, &replayed), vec![]);
    // And the result is still a file that parses to the same thing.
    assert_eq!(diff(&edited, &parse(&replayed.to_string())), vec![]);
}

#[test]
fn values_with_line_directives_survive_normalising() {
    let doc = parse("d\n{\n    #includeEtc \"caseDicts/setConstraintTypes\"\n    a 1;\n}\n");
    let text = doc.value_text(doc.get("d").unwrap());
    let mut other = parse("d 0;\n");
    other.set("d", &text).unwrap();
    assert_eq!(diff(&doc, &other), vec![]);
}

#[test]
fn errors_say_where() {
    let error = |src: &str| Document::parse(src).unwrap_err();
    let at = |src: &str| {
        let e = error(src);
        (e.line, e.column)
    };
    assert_eq!(at("a\n{\n    b 1\n}\n"), (3, 5));
    assert!(error("a\n{\n    b 1\n}\n").message.contains("`b`"));
    assert_eq!(at("a \"open;\n"), (1, 3));
    assert_eq!(at("x 1; /* open"), (1, 6));
    assert_eq!(at("a\n{\n  b 1;\n"), (2, 1));
    assert_eq!(at("a (1 2;"), (1, 7));
    assert_eq!(at("}"), (1, 1));
    assert_eq!(at("a #{ open"), (1, 3));
}
