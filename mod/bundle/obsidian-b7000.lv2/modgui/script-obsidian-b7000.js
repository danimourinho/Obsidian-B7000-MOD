function (event, funcs) {
    /* Press a switch position, or its legend, to go straight to it. */
    if (event.type !== 'start') return;
    /* Scrolling the list of cabs must not zoom the pedalboard. */
    event.icon.find('.mod-enumerated-list').on('wheel mousewheel DOMMouseScroll', function (e) { e.stopPropagation(); });
    var lastTouch = 0;
    event.icon.find('[ob-switch]').on('mousedown touchstart', function (e) {
        e.preventDefault();
        e.stopPropagation();
        if (e.type === 'touchstart') lastTouch = Date.now();
        else if (Date.now() - lastTouch < 1000) return;
        var zone = jQuery(this);
        funcs.set_port_value(zone.attr('ob-switch'), parseInt(zone.attr('ob-value'), 10));
    });
}
