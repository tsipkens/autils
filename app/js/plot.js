/* Distribution plot (d3 v4). Draws the number and mass distributions and three linked axes.
   All particle physics comes from Python; this file only draws. */

//== PLOT ================================================//
var logn = function (mu, sg, x) {
    var p = [];
    for (var ii = 0; ii < x.length; ii++) {
        p.push(Math.exp(-1 / 2 * ((Math.log(x[ii]) - Math.log(mu)) / Math.log(sg)) ** 2));
    }
    return p
}

var logspace = function (v1, v2, n) {
    v1 = Math.log(v1);
    v2 = Math.log(v2);
    var arr = [];
    var step = (v2 - v1) / (n - 1);
    for (var ii = 0; ii < n; ii++) {
        arr.push(Math.exp(v1 + (step * ii)));
    }
    return arr;
}

var linspace = function (v1, v2, n) {
    var arr = [];
    var step = (v2 - v1) / (n - 1);
    for (var ii = 0; ii < n; ii++) {
        arr.push(v1 + (step * ii));
    }
    return arr;
}

var format10 = function (no, pr) {
    var no10 = Math.log10(no)
    no10 = Math.floor(no10)
    if (Math.abs(no10) > (pr - 1)) {
        var pre = no / (10 ** no10)
        var html = pre.toPrecision(pr) + "<span class='output-unit'> ×10<sup>" + no10.toString() + "</sup></span>"
    } else {
        var html = no.toPrecision(pr)
    }
    return html
}

var dmin = 5;
var dmax = 2e3;
var d_vec = logspace(dmin, dmax, 225);

// Define color scheme.
// Series colours come from CSS variables, so the plot follows the light/dark theme.
var colors = ["", "var(--s-num)", "", "var(--s-mass)"];
var lcolors = ["", "color-mix(in srgb, var(--s-num) 7%, transparent)", "", "color-mix(in srgb, var(--s-mass) 7%, transparent)"]

var container = document.getElementById('my_dataviz'),
    width_a = Math.max(Math.min(container.clientWidth, 1000), 320)


// set the dimensions and margins of the graph
var margin = {
        top: 4,
        right: 18,
        bottom: 150,
        left: 18
    },
    width = width_a - margin.left - margin.right,
    height = 300 - margin.top - margin.bottom;

// append the svg object to the body of the page
var svg = d3.select("#my_dataviz")
    .append("svg")
    .attr("viewBox", "0 0 " + (width + margin.left + margin.right) + " " + (height + margin.top + margin.bottom))
    .attr("preserveAspectRatio", "xMidYMid meet")
    .append("g")
    .attr("transform", "translate(" + margin.left + "," + margin.top + ")");


// Add X scale
var x = d3.scaleLog()
    .domain([dmin, dmax])
    .range([0, width]);

// Add Y scale
var yMax = 1.22,
    yMin = 0;

var y = d3.scaleLinear()
    .domain([yMin, yMax])
    .range([height, 0]);

// Add a clipPath: everything out of this area won't be drawn.
var clip = svg.append("defs").append("svg:clipPath")
    .attr("id", "clip")
    .append("svg:rect")
    .attr("width", width)
    .attr("height", height)
    .attr("x", 0)
    .attr("y", 0);

// Generate plot.
var data = [];
for (ii = 0; ii < d_vec.length; ii++) {
    data.push({
        x: d_vec[ii],
        n: 0,
        m: 0
    })
}

svg.append("line")
    .attr("id", "cmd-line")
    .attr("x1", x(dmin))
    .attr("y1", y(yMin))
    .attr("x2", x(dmin))
    .attr("y2", y(yMax))
    .style("stroke-width", 1.5)
    .style("stroke-dasharray", ("3, 3"))
    .style("stroke", colors[1])
    .style("fill", "none");
svg.append("line")
    .attr("id", "mmd-line")
    .attr("x1", x(dmin))
    .attr("y1", y(yMin))
    .attr("x2", x(dmin))
    .attr("y2", y(yMax))
    .style("stroke-width", 1.5)
    .style("stroke-dasharray", ("3, 3"))
    .style("stroke", colors[3])
    .style("fill", "none");
svg.append("text")
    .attr("id", "cmd-label")
    .attr("text-anchor", "middle")
    .attr("class", "legend-label")
    .attr("x", x(75))
    .attr("y", y(1.04))
    .text("0")
svg.append("text")
    .attr("id", "mmd-label")
    .attr("text-anchor", "middle")
    .attr("class", "legend-label")
    .attr("x", x(75))
    .attr("y", y(1.04))
    .text("0")
svg.append("text")
    .attr("id", "cmd0-label")
    .attr("text-anchor", "middle")
    .attr("class", "legend-label")
    .attr("x", x(75))
    .attr("y", y(1.15))
    .attr("style", "font-weight:500;font-size:8pt;")
    .text("CMD")
svg.append("text")
    .attr("id", "mmd0-label")
    .attr("text-anchor", "middle")
    .attr("class", "legend-label")
    .attr("x", x(75))
    .attr("y", y(1.15))
    .attr("style", "font-weight:500;font-size:8pt;")
    .text("MMD")

svg.append('path')
    .datum(data)
    .attr("id", "area-n")
    .attr("d", d3.area()
        .x(function (d) {
            return x(d.x)
        })
        .y1(function (d) {
            return y(d.n)
        })
        .y0(0))
    .style('stroke', colors[1])
    .attr("stroke-width", 1.5)
    .style('fill', lcolors[1]);
svg.append('path')
    .datum(data)
    .attr("id", "area-m")
    .attr("d", d3.area()
        .x(function (d) {
            return x(d.x)
        })
        .y1(function (d) {
            return y(d.m)
        })
        .y0(0))
    .style('stroke', colors[3])
    .attr("stroke-width", 1.5)
    .style('fill', lcolors[3]);

var xValues = [5, 10, 20, 50, 100, 200, 500, 1000, 2000]
var xAxis = svg.append("g")
    .attr("transform", "translate(0," + height + ")")
    .attr("class", "axis")
    .call(d3.axisBottom(x)
        .tickValues(xValues)
        .tickFormat((d, i) => xValues[i]))

var daValues = [0.5, 1, 2, 5, 10, 20, 50, 100, 200, 500, 1000, 2000, 5000]
var dm2daValues = [0.5, 1, 2, 5, 10, 20, 50, 100, 200, 500, 1000, 2000, 5000]
var xAxis2 = svg.append("g")
    .attr("transform", "translate(0," + (height + 55) + ")")
    .attr("class", "axis")
    .attr("id", "da-axis")
    .call(d3.axisBottom(x)
        .tickValues(dm2daValues)
        .tickFormat((d, i) => daValues[i]));

var mpValues = [1e-4, 1e-3, 1e-2, 0.1, 1, 10, 100, 1000]
var dm2mpValues = [1e-4, 1e-3, 1e-2, 0.1, 1, 10, 100, 1000]
var xAxis2 = svg.append("g")
    .attr("transform", "translate(0," + (height + 110) + ")")
    .attr("class", "axis")
    .attr("id", "mp-axis")
    .call(d3.axisBottom(x)
        .tickValues(dm2mpValues)
        .tickFormat((d, i) => mpValues[i]));

//-- Add axis labels --//
// Add X axis label:
svg.append("text")
    .attr("text-anchor", "middle")
    .attr('x', width / 2)
    .attr('y', height + 32)
    .attr("class", "legend-label")
    .text("Mobility diameter [nm]");
svg.append("text")
    .attr("text-anchor", "middle")
    .attr('x', width / 2)
    .attr('y', height + 87)
    .attr("class", "legend-label")
    .text("Aerodynamic diameter [nm]");
svg.append("text")
    .attr("text-anchor", "middle")
    .attr('x', width / 2)
    .attr('y', height + 142)
    .attr("class", "legend-label")
    .text("Single particle mass, mp [fg]");

// Add circles marking the median on axes.
svg.append("circle")
    .attr("r", 4)
    .attr("cx", function (d) {
        return x(5);
    })
    .attr("cy", function (d) {
        return height;
    })
    .style('fill', colors[3])
    .style('stroke', "var(--tile)")
    .attr("stroke-width", 1.5)
    .attr("id", "mmd-circ")
svg.append("circle")
    .attr("r", 4)
    .attr("cx", function (d) {
        return x(5);
    })
    .attr("cy", function (d) {
        return height;
    })
    .style('fill', colors[1])
    .style('stroke', "var(--tile)")
    .attr("stroke-width", 1.5)
    .attr("id", "cmd-circ")

svg.append("circle")
    .attr("r", 4)
    .attr("cx", function (d) {
        return x(5);
    })
    .attr("cy", function (d) {
        return height + 55;
    })
    .style('fill', colors[3])
    .style('stroke', "var(--tile)")
    .attr("stroke-width", 1.5)
    .attr("id", "mmad-circ")

svg.append("circle")
    .attr("r", 4)
    .attr("cx", function (d) {
        return x(5);
    })
    .attr("cy", function (d) {
        return height + 55;
    })
    .style('fill', colors[1])
    .style('stroke', "var(--tile)")
    .attr("stroke-width", 1.5)
    .attr("id", "cmad-circ")
svg.append("circle")
    .attr("r", 4)
    .attr("cx", function (d) {
        return x(5);
    })
    .attr("cy", function (d) {
        return height + 110;
    })
    .style('fill', colors[3])
    .style('stroke', "var(--tile)")
    .attr("stroke-width", 1.5)
    .attr("id", "mmm-circ")
svg.append("circle")
    .attr("r", 4)
    .attr("cx", function (d) {
        return x(5);
    })
    .attr("cy", function (d) {
        return height + 110;
    })
    .style('fill', colors[1])
    .style('stroke', "var(--tile)")
    .attr("stroke-width", 1.5)
    .attr("id", "cmm-circ")

// dg, mg: count and mass median (mobility) diameters [m]; sg: GSD.
// ticks.da, ticks.mp: mobility diameters [m] at which the aerodynamic-diameter (daValues) and
// particle-mass (mpValues) ticks fall, computed by the autils Python package (null = no tick).
var plotter = function (dg, mg, sg, ticks) {
    dg = dg * 1e9
    mg = mg * 1e9
    var p_vec = logn(dg, sg, d_vec) // number pdf
    var pm_vec = logn(mg, sg, d_vec) // mass pdf

    // Update data.
    var data = [];
    for (ii = 0; ii < d_vec.length; ii++) {
        data.push({
            x: d_vec[ii],
            n: p_vec[ii],
            m: pm_vec[ii]
        })
    }

    // Update plot.
    // prepare a helper function
    var curveFunc = d3.area()
        .x(function (d) {
            return x(d.x)
        }) // Position of both line breaks on the X axis
        .y1(function (d) {
            return y(d.n)
        }) // Y position of top line breaks
        .y0(0) // Y position of bottom line breaks (0 = bottom of svg area)

    d3.select("#cmd-line")
        .transition()
        .attr("x1", x(dg))
        .attr("y1", y(yMin))
        .attr("x2", x(dg))
        .attr("y2", y(1 * 1.01))
    d3.select("#mmd-line")
        .transition()
        .attr("x1", x(mg))
        .attr("y1", y(yMin))
        .attr("x2", x(mg))
        .attr("y2", y(1 * 1.01))
    svg.select("#cmd-label")
        .transition()
        .attr("x", x(dg))
        .attr("font-size", "10pt")
        .text(dg.toFixed())
    svg.select("#mmd-label")
        .transition()
        .attr("x", x(mg))
        .attr("font-size", "10pt")
        .text(mg.toFixed())
    svg.select("#cmd0-label")
        .transition()
        .attr("x", x(dg))
    svg.select("#mmd0-label")
        .transition()
        .attr("x", x(mg))

    // Move circles marking the median on axes.
    svg.select("#cmd-circ")
        .transition()
        .attr("cx", x(dg))
    svg.select("#mmd-circ")
        .transition()
        .attr("cx", x(mg))
    svg.select("#cmad-circ")
        .transition()
        .attr("cx", x(dg))
    svg.select("#mmad-circ")
        .transition()
        .attr("cx", x(mg))
    svg.select("#cmm-circ")
        .transition()
        .attr("cx", x(dg))
    svg.select("#mmm-circ")
        .transition()
        .attr("cx", x(mg))

    //-- Move the aerodynamic diameter and particle mass ticks --------------//
    var place = function (vals) {
        // dm in nm; ticks outside the mobility axis are moved far to the left (hidden)
        return vals.map(function (v) {
            var d = (v == null) ? 0 : v * 1e9
            return (d < xValues[0] || d > xValues[xValues.length - 1]) ? 1e-10 : d
        })
    }
    dm2daValues = place(ticks.da)
    dm2mpValues = place(ticks.mp)
    svg.select("#da-axis")
        .transition()
        .call(d3.axisBottom(x)
            .tickValues(dm2daValues)
            .tickFormat((d, i) => daValues[i]))
    svg.select("#mp-axis")
        .transition()
        .call(d3.axisBottom(x)
            .tickValues(dm2mpValues)
            .tickFormat((d, i) => mpValues[i]))
    //-------------------------------------------------------//

    d3.select("#area-n")
        .datum(data)
        .transition()
        .attr("d", d3.area()
            .x(function (d) {
                return x(d.x)
            })
            .y1(function (d) {
                return y(d.n)
            })
            .y0(y(0))
        )
    d3.select("#area-m")
        .datum(data)
        .transition()
        .attr("d", d3.area()
            .x(function (d) {
                return x(d.x)
            })
            .y1(function (d) {
                return y(d.m)
            })
            .y0(y(0))
        )
}


